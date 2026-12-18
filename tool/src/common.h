// Kestrel-Meta: shared helpers (memory budget, logging, thread pool, packed
// sequences, k-mer encoding).  Header-only.
#ifndef KM_COMMON_H
#define KM_COMMON_H

#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <sched.h>
#include <string>
#include <thread>
#include <vector>

double wall_time();
void logmsg(const char *fmt, ...);
uint64_t mem_total_bytes();
uint64_t mem_available_bytes();
uint64_t mem_budget();       // bytes we allow ourselves to touch
int n_threads();
void set_n_threads(int n);

void *xmalloc(size_t n);
void *xcalloc(size_t n, size_t sz);
void *xrealloc(void *p, size_t n);
void rss_report(const char *tag);

// ---- persistent thread pool ----
extern thread_local bool g_in_pool;
struct Pool {
  int nt = 0;
  std::vector<std::thread> th;
  std::mutex mu;
  std::condition_variable cvw, cvm;
  uint64_t n = 0, nxt = 0;
  int inflight = 0;
  bool quit = false;
  const std::function<void(uint64_t, uint32_t)> *fn = nullptr;
  void init(int t);
  void worker(uint32_t tid);
  void run(uint64_t n_, const std::function<void(uint64_t, uint32_t)> &f);
  ~Pool();
};
Pool &pool();

template <class F>
void parallel_for(uint64_t n, F &&f) {
  int nt = n_threads();
  if (nt <= 1 || n == 0 || g_in_pool) {
    for (uint64_t i = 0; i < n; i++) f(i, 0);
    return;
  }
  pool().run(n, [&](uint64_t i, uint32_t t) { f(i, t); });
}

template <class F>
void parallel_for_chunks(uint64_t n, uint64_t chunk, F &&f) {
  int nt = n_threads();
  uint64_t nc = (n + chunk - 1) / chunk;
  if (nt <= 1 || nc <= 1 || g_in_pool) {
    for (uint64_t i = 0; i < n; i += chunk) f(i, std::min(chunk, n - i), 0);
    return;
  }
  pool().run(nc, [&](uint64_t j, uint32_t t) {
    uint64_t i = j * chunk;
    f(i, std::min(chunk, n - i), t);
  });
}

// ---- hashing ----
static inline uint64_t splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
static inline uint64_t mix2(uint64_t a, uint64_t b) {
  return splitmix64(a ^ (b + 0x9e3779b97f4a7c15ULL));
}

// ---- 2-bit base encoding: A=0 C=1 G=2 T=3 ----
extern int8_t B2[256];
static const char RCH[4] = {'A', 'C', 'G', 'T'};
static inline int b2(int c) { return B2[(uint8_t)c]; }
static inline int comp2(int b) { return 3 - b; }

static inline uint64_t revcomp64(uint64_t x, int k) {
  // A=00 C=01 G=10 T=11 : complement == XOR 3 per symbol, so revcomp is
  // "reverse the 2-bit symbols, then flip every bit".
  x = ((x & 0xCCCCCCCCCCCCCCCCLL) >> 2) | ((x & 0x3333333333333333LLU) << 2);
  x = ((x & 0xF0F0F0F0F0F0F0F0LLU) >> 4) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4);
  x = ((x & 0xFF00FF00FF00FF00LLU) >> 8) | ((x & 0x00FF00FF00FF00FFLLU) << 8);
  x = ((x & 0xFFFF0000FFFF0000LLU) >> 16) | ((x & 0x0000FFFF0000FFFFLLU) << 16);
  x = (x >> 32) | (x << 32);
  return (~x) >> (64 - 2 * k);
}

// encode k bases (k<=32) starting at s (ASCII) into 2k bits, first base high
static inline uint64_t encode_k(const char *s, int k) {
  uint64_t x = 0;
  for (int i = 0; i < k; i++) x = (x << 2) | (uint64_t)B2[(uint8_t)s[i]];
  return x;
}
static inline uint64_t canon64(uint64_t x, int k) {
  uint64_t y = revcomp64(x, k);
  return x < y ? x : y;
}
static inline void decode_k(uint64_t x, int k, char *s) {
  for (int i = k - 1; i >= 0; i--) {
    s[i] = RCH[x & 3];
    x >>= 2;
  }
  s[k] = 0;
}

// ---- packed read store (2 bits/base) ----
struct PackedStore {
  std::vector<uint64_t> bits;
  std::vector<uint32_t> off;   // bit offset of read i
  std::vector<uint32_t> len;   // length of read i
  uint64_t nbytes = 0;

  void reserve_reads(size_t n) {
    off.reserve(n);
    len.reserve(n);
  }
  uint32_t nreads() const { return (uint32_t)len.size(); }
  uint32_t append(const char *s, uint32_t n) {
    uint32_t id = (uint32_t)len.size();
    uint64_t bit = bits.size() * 64;
    off.push_back((uint32_t)bit);
    len.push_back(n);
    nbytes += n;
    uint64_t acc = 0;
    int nb = 0;
    for (uint32_t i = 0; i < n; i++) {
      acc = (acc << 2) | (uint64_t)B2[(uint8_t)s[i]];
      if (++nb == 32) {
        bits.push_back(acc);
        acc = 0;
        nb = 0;
      }
    }
    if (nb) {
      bits.push_back(acc << (64 - 2 * nb));
    }
    return id;
  }
  void unpack(uint32_t id, char *dst) const {
    uint32_t n = len[id];
    uint64_t b = off[id];
    for (uint32_t i = 0; i < n; i++) {
      uint64_t pos = b + 2 * (uint64_t)i;
      dst[i] = RCH[(bits[pos >> 6] >> (62 - (pos & 63))) & 3];
    }
  }
  // base without bounds gymnastics
  inline int base(uint32_t id, uint32_t i) const {
    uint64_t pos = (uint64_t)off[id] + 2 * (uint64_t)i;
    return (int)((bits[pos >> 6] >> (62 - (pos & 63))) & 3);
  }
};

#endif
