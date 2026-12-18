// Kestrel-Meta: parallel FASTQ reader implementation.
#include "fastq.h"

#include <algorithm>
#include <cstring>

#include "common.h"

bool FastqSource::start(const std::vector<std::string> &paths, int batch_reads,
                        int trim_q) {
  paths_ = paths;
  batch_reads_ = batch_reads;
  trim_q_ = trim_q;
  counts_.clear();
  for (size_t i = 0; i < paths.size(); i++)
    counts_.push_back(0);
  active_.store((int)paths.size());
  done_.store(false);
  stop_.store(false);
  for (size_t i = 0; i < paths.size(); i++)
    th_.emplace_back(&FastqSource::producer, this, (int)i);
  return true;
}

void FastqSource::stop_producers() {
  stop_.store(true);
  {
    std::lock_guard<std::mutex> lk(m_);
    cv_.notify_all();
  }
  for (auto &t : th_)
    if (t.joinable()) t.join();
  th_.clear();
  for (auto *b : q_) delete b;
  q_.clear();
  for (auto *b : pool_) delete b;
  pool_.clear();
}

Batch *FastqSource::new_batch(int fi) {
  std::unique_lock<std::mutex> lk(qm_);
  Batch *b;
  if (!pool_.empty()) {
    b = pool_.back();
    pool_.pop_back();
  } else {
    b = new Batch();
    b->seq.reserve((size_t)batch_reads_ * 200);
    b->off.reserve(batch_reads_ + 1);
  }
  lk.unlock();
  b->seq.clear();
  b->off.clear();
  b->off.push_back(0);
  b->file = fi;
  b->first = counts_[fi];
  return b;
}

void FastqSource::release(Batch *b) {
  std::lock_guard<std::mutex> lk(qm_);
  pool_.push_back(b);
  cv_.notify_all();
}

Batch *FastqSource::pop(int) {
  std::unique_lock<std::mutex> lk(m_);
  for (;;) {
    if (!q_.empty()) {
      Batch *b = q_.front();
      q_.pop_front();
      cv_.notify_all();
      return b;
    }
    if (done_.load() || active_.load() == 0 || stop_.load()) {
      cv_.notify_all();
      return nullptr;
    }
    cv_.wait(lk);
  }
}

void FastqSource::producer(int fi) {
  GzReader g;
  if (!g.open(paths_[fi].c_str())) {
    active_.fetch_sub(1);
    std::lock_guard<std::mutex> lk(m_);
    cv_.notify_all();
    return;
  }
  const size_t CAP = 1u << 22;
  std::vector<char> buf(CAP + 1024);
  std::vector<char> carry;
  Batch *cur = new_batch(fi);
  bool err = false;
  for (;;) {
    if (stop_.load()) break;
    size_t off0 = carry.size();
    if (off0) memcpy(buf.data(), carry.data(), off0);
    int64_t got = g.fill(buf.data() + off0, (int64_t)(CAP - off0));
    if (got < 0) {
      logmsg("kestrel: decompression error in %s", paths_[fi].c_str());
      err = true;
      break;
    }
    size_t total = off0 + (size_t)got;
    size_t p = 0;
    while (p < total) {
      if (buf[p] != '@') {  // recover from a bad offset
        char *nl = (char *)memchr(buf.data() + p, '\n', total - p);
        if (!nl) {
          p = total;
          break;
        }
        p = (size_t)(nl - buf.data()) + 1;
        continue;
      }
      char *nl1 = (char *)memchr(buf.data() + p, '\n', total - p);
      if (!nl1) {
        p = total;
        break;
      }
      size_t s0 = (size_t)(nl1 - buf.data()) + 1;
      if (s0 >= total) {
        p = total;
        break;
      }
      char *nl2 = (char *)memchr(buf.data() + s0, '\n', total - s0);
      if (!nl2) {
        break;
      }
      size_t q0 = (size_t)(nl2 - buf.data()) + 1;
      if (q0 >= total) {
        p = total;
        break;
      }
      char *nl3 = (char *)memchr(buf.data() + q0, '\n', total - q0);
      if (!nl3) {
        break;
      }
      size_t q1 = (size_t)(nl3 - buf.data()) + 1;
      if (q1 >= total) {
        p = total;
        break;
      }
      char *nl4 = (size_t)(q1) < total ? (char *)memchr(buf.data() + q1, '\n', total - q1)
                                       : nullptr;
      if (!nl4) break;
      size_t s1 = (size_t)(nl2 - buf.data());
      size_t e1 = (size_t)(nl4 - buf.data());
      if (s1 > s0 && buf[s1 - 1] == '\r') s1--;
      size_t el = e1 > q1 && buf[e1 - 1] == '\r' ? e1 - 1 : e1;
      int n = (int)(s1 - s0);
      if (n > 0 && (int)(el - q1) == n) {
        int lo = 0, hi = n;
        mott_trim(buf.data() + s0, buf.data() + q1, n, trim_q_, lo, hi);
        if (hi - lo < 24) {
          lo = 0;
          hi = n;
        }
        {
          cur->seq.insert(cur->seq.end(), buf.data() + s0 + lo, buf.data() + s0 + hi);
          cur->off.push_back((uint32_t)cur->seq.size());
          counts_[fi]++;
          if ((int)cur->off.size() - 1 >= batch_reads_) {
            {
              std::unique_lock<std::mutex> lk(m_);
              while (q_.size() >= (size_t)(4 * n_threads()) && !stop_.load()) {
                cv_.wait(lk);
              }
              if (stop_.load()) break;
              q_.push_back(cur);
              cv_.notify_all();
            }
            cur = new_batch(fi);
          }
        }
      }
      if (!(n > 0 && (int)(el - q1) == n)) {
        cur->off.push_back((uint32_t)cur->seq.size());  // keep mate indices aligned
        counts_[fi]++;
      }
      p = (size_t)(nl4 - buf.data()) + 1;
    }
    carry.assign(buf.data() + p, buf.data() + total);
    if (got == 0) break;  // EOF
    if (carry.size() > CAP / 2) {
      logmsg("kestrel: overlong record in %s", paths_[fi].c_str());
      err = true;
      break;
    }
  }
  if (cur->n()) {
    std::unique_lock<std::mutex> lk(m_);
    q_.push_back(cur);
    cv_.notify_all();
  } else {
    release(cur);
  }
  g.close();
  active_.fetch_sub(1);
  {
    std::lock_guard<std::mutex> lk(m_);
    if (active_.load() == 0) done_.store(true);
    cv_.notify_all();
  }
  (void)err;
}
