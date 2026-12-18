// Kestrel-Meta: paired-end scaffolding of simplified contigs.
// Reads are placed on contigs through a sampled de Bruijn k-mer index, FR links
// between contig ends are aggregated, and mutually-best well supported links
// are joined with an N gap sized from the observed insert distribution.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <mutex>
#include <numeric>

#include "common.h"
#include "fastq.h"
#include "ktab.h"
#include "pipeline.h"

namespace {

struct KV {
  std::vector<uint64_t> key, val;
  size_t mask = 0;
  static constexpr uint64_t NOVAL = ~0ULL;
  void build(const std::vector<uint64_t> &ks, const std::vector<uint64_t> &vs) {
    size_t cap = 16;
    while (cap < ks.size() * 4 / 3 + 16) cap <<= 1;
    key.assign(cap, K_EMPTY);
    val.assign(cap, 0);
    mask = cap - 1;
    for (size_t i = 0; i < ks.size(); i++) {
      size_t h = (size_t)(splitmix64(ks[i]) & mask);
      while (key[h] != K_EMPTY) h = (h + 1) & mask;
      key[h] = ks[i];
      val[h] = vs[i];
    }
  }
  inline uint64_t get(uint64_t kk) const {
    size_t h = (size_t)(splitmix64(kk) & mask);
    while (key[h] != K_EMPTY) {
      if (key[h] == kk) return val[h];
      h = (h + 1) & mask;
    }
    return NOVAL;
  }
};

struct LinkAgg {
  struct Ent {
    uint64_t k = 0;
    uint64_t cnt = 0;
    double t = 0, t2 = 0;
  };
  std::vector<Ent> tab;
  size_t mask = 0, used = 0;
  void init(size_t n) {
    size_t cap = 1024;
    while (cap < n * 2) cap <<= 1;
    tab.assign(cap, Ent());
    mask = cap - 1;
  }
  void add(uint64_t key, double tval) {
    size_t h = (size_t)(splitmix64(key * 0x9e3779b97f4a7c15ULL) & mask);
    for (size_t p = 0; p < 512; p++) {
      Ent &e = tab[h];
      if (e.k == 0) {
        e.k = key + 1;
        e.cnt = 1;
        e.t = tval;
        e.t2 = tval * tval;
        used++;
        if (used * 2 > tab.size()) grow();
        return;
      }
      if (e.k == key + 1) {
        e.cnt++;
        e.t += tval;
        e.t2 += tval * tval;
        return;
      }
      h = (h + 1) & mask;
    }
  }
  void grow() {
    std::vector<Ent> old = std::move(tab);
    size_t cap = old.size() * 2;
    tab.assign(cap, Ent());
    mask = cap - 1;
    for (auto &e : old)
      if (e.k) {
        uint64_t key = e.k - 1;
        size_t h = (size_t)(splitmix64(key * 0x9e3779b97f4a7c15ULL) & mask);
        while (tab[h].k) h = (h + 1) & mask;
        tab[h] = e;
      }
  }
};

struct Vote {
  uint32_t cid, q, p;
  int fwd;
};

}  // namespace

int scaffolding(const Args &a, Contigs &in, Contigs &out) {
  double t0 = wall_time();
  int rl = probe_read_len(a.files[0]);
  int k = a.k > 0 ? a.k : 31;
  if (rl > 0 && rl - 12 < k) k = (rl - 12) | 1;
  if (k > 31) k = 31;
  if ((k & 1) == 0) k--;
  const uint64_t km = (1ULL << (2 * k)) - 1;
  uint32_t nc = in.n();
  uint64_t cbases = in.pool.size();
  if (nc < 2 || cbases < 2000) return 0;
  uint64_t budget = mem_budget();
  // contig k-mers are indexed at stride cstride, reads queried at stride 1
  int cstride = a.stride > 0 ? a.stride : 1;
  while ((double)cbases / (double)cstride * 21.4 > budget * 0.22 && cstride < 512)
    cstride *= 2;
  const int rstride = 1;
  logmsg("scaffolding: %u contigs %.1f Mbp, k=%d, contig stride=%d", nc, cbases / 1e6, k,
         cstride);

  std::vector<uint64_t> ks, vs;
  ks.reserve(cbases / cstride + 8);
  vs.reserve(cbases / cstride + 8);
  std::vector<uint32_t> clen(nc);
  for (uint32_t i = 0; i < nc; i++) {
    clen[i] = in.len[i];
    const char *s = in.at(i);
    for (uint32_t p = 0; p + (uint32_t)k <= in.len[i]; p += cstride) {
      uint64_t x = encode_k(s + p, k);
      uint64_t r = revcomp64(x, k);
      ks.push_back(x < r ? x : r);
      vs.push_back(((uint64_t)i << 32) | p);
    }
  }
  KV map;
  map.build(ks, vs);
  std::vector<uint64_t>().swap(ks);
  std::vector<uint64_t>().swap(vs);

  // ---- place reads
  FastqSource src;
  src.start(a.files, 16384, 0);
  std::vector<std::vector<int32_t>> ctf(2), psf(2);
  std::vector<std::vector<int8_t>> stf(2);
  std::mutex growm;
  auto ensure = [&](int fi, size_t need) {
    std::lock_guard<std::mutex> lk(growm);
    if (ctf[fi].size() >= need) return;
    size_t ns = need + 8 * (size_t)n_threads() * 16384;
    ctf[fi].resize(ns, -1);
    psf[fi].resize(ns, 0);
    stf[fi].resize(ns, 0);
  };
  int nt = n_threads();
  std::vector<Batch *> group(nt);
  std::atomic<uint64_t> nrd[2], nmp[2];
  nrd[0].store(0);
  nrd[1].store(0);
  nmp[0].store(0);
  nmp[1].store(0);
  std::vector<std::vector<Vote>> votes(nt);
  for (;;) {
    int gn = 0;
    while (gn < nt) {
      Batch *b = src.pop();
      if (!b) break;
      group[gn++] = b;
    }
    if (gn == 0) break;
    pool().run(gn, [&](uint64_t gi, uint32_t t) {
      Batch *b = group[gi];
      int fi = b->file > 1 ? 1 : (int)b->file;
      ensure(fi, (size_t)b->first + b->n() + 1);
      std::vector<Vote> &V = votes[t];
      std::vector<uint32_t> cc, cn;
      for (uint32_t r = 0; r < b->n(); r++) {
        uint32_t o = b->off[r], L = b->off[r + 1] - o;
        size_t gi2 = (size_t)b->first + r;
        if (L < (uint32_t)(2 * k)) continue;
        const char *s = b->seq.data() + o;
        V.clear();
        for (uint32_t p = 0; p + (uint32_t)k <= L; p += rstride) {
          uint64_t x = encode_k(s + p, k);
          uint64_t rv = revcomp64(x, k);
          uint64_t c = x < rv ? x : rv;
          uint64_t v = map.get(c);
          if (v == KV::NOVAL) continue;
          V.push_back(Vote{(uint32_t)(v >> 32), (uint32_t)(v & 0xffffffffu), p, x == c ? 1 : -1});
        }
        if (V.size() < 2) continue;
        cc.clear();
        cn.clear();
        for (auto &v : V) {
          size_t z;
          for (z = 0; z < cc.size(); z++)
            if (cc[z] == v.cid) break;
          if (z == cc.size()) {
            cc.push_back(v.cid);
            cn.push_back(0);
          }
          cn[z]++;
        }
        uint32_t best = 0, second = 0;
        size_t bi = 0;
        for (size_t z = 0; z < cc.size(); z++) {
          if (cn[z] > best) {
            second = best;
            best = cn[z];
            bi = z;
          } else if (cn[z] > second)
            second = cn[z];
        }
        if (best < 4 || best < second * 3) continue;
        uint32_t want = cc[bi];
        int64_t sf = 0, sr = 0;
        uint32_t nf = 0, nr = 0;
        for (auto &v : V) {
          if (v.cid != want) continue;
          if (v.fwd > 0) {
            sf += (int64_t)v.q - (int64_t)v.p;
            nf++;
          } else {
            sr += (int64_t)v.q + (int64_t)v.p;
            nr++;
          }
        }
        ctf[fi][gi2] = (int32_t)want;
        if (nf >= nr) {
          stf[fi][gi2] = 1;
          psf[fi][gi2] = (int32_t)(sf / (int64_t)(nf ? nf : 1));
        } else {
          stf[fi][gi2] = -1;
          // for a reverse-strand read the anchors satisfy q + p = a + L - k
          psf[fi][gi2] = (int32_t)(sr / (int64_t)(nr ? nr : 1)) - (int32_t)L + k;
        }
        nmp[fi].fetch_add(1, std::memory_order_relaxed);
      }
      nrd[fi].fetch_add(b->n(), std::memory_order_relaxed);
      src.release(b);
    });
  }
  src.stop_producers();
  if (ctf[1].empty()) return 0;
  logmsg("scaffolding: placed %.2f M/%.2f M reads (%.0f%% / %.0f%%)",
         nmp[0].load() / 1e6, nmp[1].load() / 1e6,
         nrd[0].load() ? 100.0 * nmp[0].load() / nrd[0].load() : 0,
         nrd[1].load() ? 100.0 * nmp[1].load() / nrd[1].load() : 0);
  size_t np = std::min(ctf[0].size(), ctf[1].size());
  {
    size_t lim = std::min(ctf[0].size(), (size_t)1);
    (void)lim;
  }

  // ---- insert size (span = pR - pF for same-contig FR pairs).  Long contigs
  // only: with short contigs the observed span is truncated by the contig end
  // and its mode no longer reflects the library.
  std::vector<uint64_t> ih(8192, 0);
  uint64_t dbg_same = 0, dbg_opp = 0, dbg_ord = 0;
  for (int pass = 0; pass < 3; pass++) {
    uint32_t minlen = pass == 0 ? 1500 : (pass == 1 ? 600 : 0);
    std::fill(ih.begin(), ih.end(), 0);
    dbg_same = dbg_opp = dbg_ord = 0;
    for (size_t i = 0; i < np; i++) {
      int32_t c0 = ctf[0][i], c1 = ctf[1][i];
      if (c0 < 0 || c1 < 0 || c0 != c1) continue;
      if ((uint32_t)c0 >= nc || clen[c0] < minlen) continue;
      dbg_same++;
      int8_t s0 = stf[0][i], s1 = stf[1][i];
      if (s0 == s1) continue;
      dbg_opp++;
      int32_t p0 = psf[0][i], p1 = psf[1][i];
      if (s0 < 0) std::swap(p0, p1);
      if (p1 <= p0) continue;
      dbg_ord++;
      if (p1 - p0 < 8192) ih[p1 - p0]++;
    }
    if (dbg_ord >= 500) break;
  }
  logmsg("scaffold dbg: placed pairs same-contig=%llu opposite=%llu ordered=%llu",
         (unsigned long long)dbg_same, (unsigned long long)dbg_opp,
         (unsigned long long)dbg_ord);
  uint64_t bm = 0, tot = 0;
  size_t bi = 0;
  for (size_t i = 10; i < ih.size(); i++) {
    tot += ih[i];
    if (ih[i] > bm) {
      bm = ih[i];
      bi = i;
    }
  }
  // Mode-based estimate first; when contigs are short many mate pairs overlap,
  // piling the distribution near zero, so fall back to a high percentile.
  if (tot >= 200 && bi < 50) {
    uint64_t want = tot * 3 / 4, acc = 0;
    size_t q = 0;
    for (size_t i = 10; i < ih.size(); i++) {
      acc += ih[i];
      if (acc >= want) {
        q = i;
        break;
      }
    }
    if (q >= 50) {
      logmsg("scaffolding: span mode %zu implausible, using 75th percentile %zu",
             bi, q);
      bi = q;
    }
  }
  if (tot < 200 || bi < 20) {
    logmsg("scaffolding: no insert estimate (%llu pairs) - skipping", (unsigned long long)tot);
    return 0;
  }
  double span = (double)bi;
  // robust span: median around the mode
  {
    uint64_t acc = 0;
    size_t lo = bi > 600 ? bi - 600 : 0, hi = std::min(ih.size() - 1, bi + 600);
    uint64_t sub = 0;
    for (size_t i = lo; i <= hi; i++) sub += ih[i];
    for (size_t i = lo; i <= hi; i++) {
      acc += ih[i];
      if (acc * 2 >= sub) {
        span = (double)i;
        break;
      }
    }
  }
  logmsg("scaffolding: insert span %.0f bp (%.2f M same-contig FR pairs)", span,
         tot / 1e6);

  // ---- links between contigs
  LinkAgg la;
  la.init(1 << 16);
  uint64_t nlink = 0;
  for (size_t i = 0; i < np; i++) {
    int32_t c0 = ctf[0][i], c1 = ctf[1][i];
    if (c0 < 0 || c1 < 0 || c0 == c1) continue;
    int8_t s0 = stf[0][i], s1 = stf[1][i];
    if (s0 == s1) continue;
    uint32_t left, right;
    int32_t pl, pr;
    if (s0 > 0) {
      left = (uint32_t)c0;
      right = (uint32_t)c1;
      pl = psf[0][i];
      pr = psf[1][i];
    } else {
      left = (uint32_t)c1;
      right = (uint32_t)c0;
      pl = psf[1][i];
      pr = psf[0][i];
    }
    la.add(((uint64_t)left << 32) | right, (double)((int64_t)clen[left] - pl + pr));
    nlink++;
  }
  logmsg("scaffolding: %llu cross-contig FR pairs, %zu linked pairs",
         (unsigned long long)nlink, la.used);

  struct Best {
    uint32_t other = 0;
    uint64_t cnt = 0;
    double gap = 0;
  };
  std::vector<Best> rbest(nc), lbest(nc);
  for (auto &e : la.tab) {
    if (e.k == 0 || e.cnt < 3) continue;
    uint64_t kk = e.k - 1;
    uint32_t L = (uint32_t)(kk >> 32), R = (uint32_t)(kk & 0xffffffffu);
    if (L >= nc || R >= nc) continue;
    double mt = e.t / (double)e.cnt;
    double var = e.t2 / (double)e.cnt - mt * mt;
    if (var < 0) var = 0;
    if (mt > span * 4.0 + 4000) continue;
    if (std::sqrt(var) > span * 0.7 + 300) continue;
    double gap = span - mt;
    if (gap < -100 || gap > span * 4.0 + 8000) continue;
    if (e.cnt > rbest[L].cnt) rbest[L] = Best{R, e.cnt, gap};
    if (e.cnt > lbest[R].cnt) lbest[R] = Best{L, e.cnt, gap};
  }
  struct J {
    uint32_t l, r;
    uint64_t cnt;
    int64_t gap;
  };
  std::vector<J> js;
  for (uint32_t i = 0; i < nc; i++) {
    uint32_t j = rbest[i].other;
    if (rbest[i].cnt < 4 || j == i) continue;
    if (lbest[j].other != i || lbest[j].cnt < 4) continue;
    js.push_back(J{i, j, rbest[i].cnt, (int64_t)llround(rbest[i].gap)});
  }
  std::sort(js.begin(), js.end(), [](const J &x, const J &y) { return x.cnt > y.cnt; });
  std::vector<int32_t> nxt(nc, -1), gapv(nc, 0);
  std::vector<char> rused(nc, 0), lused(nc, 0);
  uint64_t nj = 0;
  for (auto &j : js) {
    if (rused[j.l] || lused[j.r]) continue;
    rused[j.l] = 1;
    lused[j.r] = 1;
    nxt[j.l] = (int32_t)j.r;
    gapv[j.l] = j.gap;
    nj++;
  }
  logmsg("scaffolding: %llu joins", (unsigned long long)nj);
  if (!nj) return 0;

  std::vector<char> haspred(nc, 0), done(nc, 0);
  for (uint32_t i = 0; i < nc; i++)
    if (nxt[i] >= 0) haspred[(uint32_t)nxt[i]] = 1;
  std::vector<char> buf;
  for (uint32_t i = 0; i < nc; i++) {
    if (haspred[i]) continue;
    buf.clear();
    uint32_t cur = i;
    int32_t prev = -1;
    double csum = 0;
    uint64_t blen = 0;
    int guard = 0;
    while (guard++ < (int)nc + 2) {
      if (done[cur]) break;
      done[cur] = 1;
      const char *s = in.at(cur);
      if (!buf.empty() && prev >= 0) {
        int64_t gp = gapv[(uint32_t)prev];
        if (gp < 0) gp = 0;
        if (gp > span * 4 + 8000) gp = (int64_t)(span * 4 + 8000);
        buf.insert(buf.end(), (size_t)gp, 'N');
      }
      buf.insert(buf.end(), s, s + clen[cur]);
      csum += (double)in.cov[cur] * clen[cur];
      blen += clen[cur];
      prev = (int32_t)cur;
      if (nxt[cur] < 0) break;
      cur = (uint32_t)nxt[cur];
    }
    if (buf.empty()) continue;
    out.push(buf.data(), (uint32_t)buf.size(), csum / (double)std::max<uint64_t>(1, blen));
  }
  logmsg("scaffolding: %u scaffolds, %.1f Mbp, %.0f s", out.n(), out.pool.size() / 1e6,
         wall_time() - t0);
  return 1;
}
