// Kestrel-Meta: parallel FASTQ reader (gzip -> parse -> quality trim -> batches)
#ifndef KM_FASTQ_H
#define KM_FASTQ_H

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "gz.h"

struct Batch {
  std::vector<char> seq;
  std::vector<uint32_t> off;  // size n+1
  uint64_t first = 0;         // index of first read within its file
  int file = 0;
  uint32_t n() const { return (uint32_t)off.size() - 1; }
};

class FastqSource {
 public:
  // paths in manifest order; illumina gives R1,R2
  bool start(const std::vector<std::string> &paths, int batch_reads, int trim_q);
  Batch *pop(int wait_ms = -1);  // nullptr when all producers are done
  void release(Batch *b);
  bool running() const { return !done_.load(); }
  uint64_t nreads(int f) const { return counts_[f]; }
  int nfiles() const { return (int)paths_.size(); }
  void stop_producers();

 private:
  void producer(int fi);
  Batch *new_batch(int fi);

  std::vector<std::string> paths_;
  int batch_reads_ = 8192, trim_q_ = 0;
  std::vector<std::thread> th_;
  std::mutex m_;
  std::condition_variable cv_;
  std::deque<Batch *> q_;
  std::deque<Batch *> pool_;
  std::vector<uint64_t> counts_;
  std::atomic<int> active_{0};
  std::atomic<bool> done_{false}, stop_{false};
  std::mutex qm_;
};

// trim a read with Mott's algorithm; returns [lo,hi)
static inline void mott_trim(const char *s, const char *q, int n, int T, int &lo,
                             int &hi) {
  lo = 0;
  hi = n;
  if (T <= 0 || n < 8) return;
  double sum = 0, minsum = 0, best = 0, bsum = 0;
  int argmin = 0, argmax = n;
  for (int i = 0; i < n; i++) {
    sum += (double)((uint8_t)q[i]) - 33.0 - T;
    if (sum < minsum) {
      minsum = sum;
      argmin = i + 1;
    }
  }
  for (int i = argmin; i < n; i++) {
    bsum += (double)((uint8_t)q[i]) - 33.0 - T;
    if (bsum > best) {
      best = bsum;
      argmax = i + 1;
    }
  }
  if (argmax - argmin < 32 || argmax - argmin > n) return;
  lo = argmin;
  hi = argmax;
}

#endif
