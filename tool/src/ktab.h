// Kestrel-Meta: concurrent open-addressed k-mer counter.
// Slots hold key = canonical k-mer + 1 (k<=31 -> 62 bits, so key!=0 marks a
// touched slot and the array can be calloc'd lazily).  cnt==0 with key!=0 is a
// tombstone left by a singleton sweep.  Memory stays bounded: when the table
// reaches its high-water mark at the configured cap, low-count entries are
// swept in parallel so well supported k-mers keep their slots.
#ifndef KM_KTAB_H
#define KM_KTAB_H

#include <atomic>
#include <cstdint>
#include <cstring>
#include <vector>

#include "common.h"

static const size_t K_NONE = (size_t)-1;
static const uint64_t K_EMPTY = 0xFFFFFFFFFFFFFFFFULL;

struct Ktab {
  uint64_t *key = nullptr;  // k+1, 0 = never used
  uint8_t *cnt = nullptr;   // 0 = free/tombstone
  uint8_t *flag = nullptr;  // deg_out(0-2) deg_in(3-5) visited(6) calc(7)
  size_t cap = 0, mask = 0;
  std::atomic<uint64_t> n{0};
  std::atomic<uint64_t> nslot{0};
  std::atomic<size_t> hiwat{0};
  uint64_t drops = 0, sweeps = 0;
  int k = 0;
  size_t maxcap = 0;
  uint64_t km = 0;

  ~Ktab() { destroy(); }
  void destroy() {
    free(key);
    free(cnt);
    free(flag);
    key = nullptr;
    cnt = nullptr;
    flag = nullptr;
    cap = 0;
  }
  static size_t next_pow2(uint64_t v) {
    size_t p = 16;
    while (p < v) p <<= 1;
    return p;
  }
  void alloc(size_t slots) {
    cap = next_pow2(slots);
    mask = cap - 1;
    key = (uint64_t *)xcalloc(cap, sizeof(uint64_t));
    cnt = (uint8_t *)xcalloc(cap, 1);
    n.store(0);
    nslot.store(0);
    hiwat.store(cap - cap / 50);
  }
  size_t size() const { return n.load(std::memory_order_relaxed); }
  inline uint64_t canon(uint64_t x) const {
    uint64_t y = revcomp64(x, k);
    return x < y ? x : y;
  }
  inline size_t hslot(uint64_t k64) const { return (size_t)(splitmix64(k64) & mask); }
  // slot of canonical kmer c, or K_NONE
  inline size_t find(uint64_t c) const {
    const uint64_t kk = c + 1;
    size_t i = hslot(c);
    for (uint64_t p = 0; p <= cap; p++) {
      uint64_t v = __atomic_load_n(key + i, __ATOMIC_RELAXED);
      if (v == kk) {
        if (__atomic_load_n(cnt + i, __ATOMIC_RELAXED)) return i;
        return K_NONE;
      }
      if (v == 0) return K_NONE;
      i = (i + 1) & mask;
    }
    return K_NONE;
  }
  inline uint32_t count_at(size_t s) const { return cnt[s]; }

  void add(uint64_t c) {
    const uint64_t kk = c + 1;
    size_t i = hslot(c);
    size_t free_slot = K_NONE;
    uint64_t p = 0;
    for (; p < 4096; p++) {
      uint64_t v = __atomic_load_n(key + i, __ATOMIC_RELAXED);
      if (v == kk) {
        if (__atomic_load_n(cnt + i, __ATOMIC_ACQUIRE)) {
          if (__atomic_load_n(cnt + i, __ATOMIC_RELAXED) < 255)
            __atomic_add_fetch(cnt + i, 1, __ATOMIC_RELAXED);
        } else {
          // reuse our own tombstone
          __atomic_store_n(cnt + i, (uint8_t)1, __ATOMIC_RELAXED);
          n.fetch_add(1, std::memory_order_relaxed);
        }
        return;
      }
      if (v == 0) {
        free_slot = i;
        break;
      }
      if (free_slot == K_NONE && !__atomic_load_n(cnt + i, __ATOMIC_RELAXED))
        free_slot = i;  // tombstone of another kmer: fallback
      i = (i + 1) & mask;
    }
    if (free_slot == K_NONE) {
      __atomic_fetch_add(&drops, 1, std::memory_order_relaxed);
      return;
    }
    uint64_t fv = __atomic_load_n(key + free_slot, __ATOMIC_RELAXED);
    if (fv == 0) {
      if (n.load(std::memory_order_relaxed) >= hiwat.load(std::memory_order_relaxed)) {
        __atomic_fetch_add(&drops, 1, std::memory_order_relaxed);
        return;
      }
      uint64_t expect = 0;
      if (!__atomic_compare_exchange_n(key + free_slot, &expect, kk, false,
                                       __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
        add_slow(c);
        return;
      }
      nslot.fetch_add(1, std::memory_order_relaxed);
      __atomic_store_n(cnt + free_slot, (uint8_t)1, __ATOMIC_RELAXED);
      n.fetch_add(1, std::memory_order_relaxed);
      return;
    }
    // claim the tombstone only if nobody else grabbed it first
    uint8_t expect = 0;
    if (__atomic_compare_exchange_n(cnt + free_slot, &expect, (uint8_t)1, false,
                                    __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
      n.fetch_add(1, std::memory_order_relaxed);
      return;
    }
    add_slow(c);
  }

  void add_slow(uint64_t c) {
    const uint64_t kk = c + 1;
    size_t i = (hslot(c) + 1) & mask;
    for (uint64_t p = 0; p < 1024; p++, i = (i + 1) & mask) {
      uint64_t v = __atomic_load_n(key + i, __ATOMIC_RELAXED);
      if (v == kk) {
        if (__atomic_load_n(cnt + i, __ATOMIC_RELAXED)) {
          if (__atomic_load_n(cnt + i, __ATOMIC_RELAXED) < 255)
            __atomic_add_fetch(cnt + i, 1, __ATOMIC_RELAXED);
        } else {
          uint8_t e = 0;
          if (__atomic_compare_exchange_n(cnt + i, &e, (uint8_t)1, false,
                                          __ATOMIC_RELAXED, __ATOMIC_RELAXED))
            n.fetch_add(1, std::memory_order_relaxed);
          else if (__atomic_load_n(cnt + i, __ATOMIC_RELAXED) < 255)
            __atomic_add_fetch(cnt + i, 1, __ATOMIC_RELAXED);
        }
        return;
      }
      if (v == 0) {
        if (n.load(std::memory_order_relaxed) >= hiwat.load(std::memory_order_relaxed)) {
          __atomic_fetch_add(&drops, 1, std::memory_order_relaxed);
          return;
        }
        uint64_t expect = 0;
        if (__atomic_compare_exchange_n(key + i, &expect, kk, false, __ATOMIC_RELAXED,
                                        __ATOMIC_RELAXED)) {
          nslot.fetch_add(1, std::memory_order_relaxed);
          __atomic_store_n(cnt + i, (uint8_t)1, __ATOMIC_RELAXED);
          n.fetch_add(1, std::memory_order_relaxed);
          return;
        }
      }
    }
    __atomic_fetch_add(&drops, 1, std::memory_order_relaxed);
  }

  void insert_unchecked(uint64_t c, uint32_t count) {
    const uint64_t kk = c + 1;
    size_t i = hslot(c);
    for (;;) {
      uint64_t expect = 0;
      if (__atomic_compare_exchange_n(key + i, &expect, kk, false, __ATOMIC_RELAXED,
                                      __ATOMIC_RELAXED)) {
        nslot.fetch_add(1, std::memory_order_relaxed);
        break;
      }
      if (expect == kk) break;
      i = (i + 1) & mask;
    }
    cnt[i] = (uint8_t)(count > 255 ? 255 : count);
    n.fetch_add(1, std::memory_order_relaxed);
  }

  // parallel sweep of entries with cnt <= thr (call at a quiescent point)
  size_t sweep(uint8_t thr) {
    std::atomic<uint64_t> freed(0);
    sweeps++;
    parallel_for_chunks(cap, 1 << 18, [&](uint64_t lo, uint64_t hi, uint32_t t) {
      uint64_t c = 0;
      for (uint64_t i = lo; i < lo + hi; i++) {
        if (key[i] && cnt[i] && cnt[i] <= thr) {
          cnt[i] = 0;
          c++;
        }
      }
      if (c) freed.fetch_add(c, std::memory_order_relaxed);
    });
    n.fetch_sub(freed.load(), std::memory_order_relaxed);
    return freed.load();
  }

  // remove tombstones with backward-shift deletion (single threaded)
  size_t compact() {
    size_t removed = 0;
    for (size_t i = 0; i < cap; i++) {
      if (key[i] == 0 || cnt[i]) continue;
      size_t hole = i;
      key[hole] = 0;
      size_t j = (i + 1) & mask;
      while (key[j]) {
        size_t k0 = hslot(key[j] - 1);
        if (((hole - k0) & mask) < ((j - k0) & mask)) {
          key[hole] = key[j];
          cnt[hole] = cnt[j];
          hole = j;
          key[hole] = 0;
        }
        j = (j + 1) & mask;
      }
      removed++;
    }
    nslot.fetch_sub(removed, std::memory_order_relaxed);
    return removed;
  }

  Ktab *grow() {
    size_t need = cap * 2;
    if (maxcap && need > maxcap) need = maxcap;
    if (need <= cap) return nullptr;
    Ktab *t2 = new Ktab();
    t2->k = k;
    t2->km = km;
    t2->maxcap = maxcap;
    t2->alloc(need);
    parallel_for_chunks(cap, 1 << 18, [&](uint64_t lo, uint64_t hi, uint32_t t) {
      for (uint64_t i = lo; i < lo + hi; i++) {
        if (key[i] && cnt[i]) t2->insert_unchecked(key[i] - 1, cnt[i]);
      }
    });
    t2->drops = drops;
    t2->sweeps = sweeps;
    return t2;
  }

  void histogram(uint64_t *h, int hlen) const {
    std::vector<std::vector<uint64_t>> parts(n_threads(), std::vector<uint64_t>(hlen, 0));
    parallel_for_chunks(cap, 1 << 18, [&](uint64_t lo, uint64_t hi, uint32_t t) {
      uint64_t *pp = parts[t].data();
      for (uint64_t i = lo; i < lo + hi; i++) {
        if (!key[i]) continue;
        uint32_t c = cnt[i];
        if (!c) continue;
        pp[c >= (uint32_t)hlen ? hlen - 1 : c]++;
      }
    });
    for (int i = 0; i < hlen; i++) h[i] = 0;
    for (auto &p : parts)
      for (int i = 0; i < hlen; i++) h[i] += p[i];
  }
};

#endif
