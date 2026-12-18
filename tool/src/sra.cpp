// Kestrel-Meta: Illumina short-read assembly.
//  pass 1  bounded-memory concurrent k-mer counting (sticky singleton sweeps)
//  pass 2  unitig walk on the de Bruijn graph
//  pass 3  iterative unitig-graph simplification (tips, bubbles, unique joins)
//  pass 4  paired-end scaffolding (scaf.cpp)
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <string>

#include "common.h"
#include "fastq.h"
#include "ktab.h"
#include "pipeline.h"

void Contigs::push(const char *s, uint32_t n_, float c) {
  off.push_back((uint32_t)pool.size());
  len.push_back(n_);
  cov.push_back(c);
  pool.insert(pool.end(), s, s + n_);
}

namespace {

struct SG {
  Ktab *tab = nullptr;
  int k = 0;
  uint64_t km = 0;
  uint32_t cut = 2;
};
SG g;

static inline uint64_t canop(uint64_t v) {
  uint64_t r = revcomp64(v, g.k);
  return v < r ? v : r;
}
static inline size_t slot_of_val(uint64_t v) { return g.tab->find(canop(v)); }
static inline bool solid_slot(size_t s) {
  return s != K_NONE && g.tab->cnt[s] >= g.cut;
}
static inline void ensure_deg(size_t s) {
  uint8_t fl = g.tab->flag[s];
  if (fl & 0x80) return;
  uint64_t x = g.tab->key[s] - 1;
  int dout = 0, din = 0;
  int sh = 2 * g.k - 2;
  for (int b = 0; b < 4; b++) {
    uint64_t y = ((x << 2) | (uint64_t)b) & g.km;
    if (solid_slot(g.tab->find(canop(y)))) dout++;
    uint64_t z = ((x >> 2) | ((uint64_t)b << sh)) & g.km;
    if (solid_slot(g.tab->find(canop(z)))) din++;
  }
  __atomic_fetch_or(g.tab->flag + s, (uint8_t)(0x80 | (dout & 7) | ((din & 7) << 3)),
                    __ATOMIC_RELAXED);
}
static inline bool strand_deg(uint64_t v, int *o, int *i) {
  uint64_t c = canop(v);
  size_t s = g.tab->find(c);
  if (s == K_NONE || g.tab->cnt[s] < g.cut) {
    *o = *i = 0;
    return false;
  }
  ensure_deg(s);
  uint8_t fl = g.tab->flag[s];
  int dout = fl & 7, din = (fl >> 3) & 7;
  if (v == c) {
    *o = dout;
    *i = din;
  } else {
    *o = din;
    *i = dout;
  }
  return true;
}
static inline bool uniq_ext(uint64_t v, uint64_t *nxt, int *base) {
  for (int b = 0; b < 4; b++) {
    uint64_t y = ((v << 2) | (uint64_t)b) & g.km;
    if (solid_slot(slot_of_val(y))) {
      *nxt = y;
      *base = b;
      return true;
    }
  }
  return false;
}
static inline bool is_start(uint64_t x) {
  int o, i;
  if (!strand_deg(x, &o, &i)) return false;
  if (i != 1) return true;
  int sh = 2 * g.k - 2;
  for (int b = 0; b < 4; b++) {
    uint64_t y = ((x >> 2) | ((uint64_t)b << sh)) & g.km;
    if (solid_slot(slot_of_val(y))) {
      int o2, i2;
      strand_deg(y, &o2, &i2);
      return o2 != 1;
    }
  }
  return true;
}

struct RawU {
  uint32_t off, len;
  float cov;
};

// generation-stamped set for loop detection inside one walk
struct SeenSet {
  std::vector<uint64_t> key;
  std::vector<uint32_t> gen;
  uint32_t g = 1;
  size_t m = 0;
  void init(size_t cap) {
    key.assign(cap, 0);
    gen.assign(cap, 0);
    m = cap - 1;
    g = 1;
  }
  void reset() {
    g++;
    if (g == 0) {
      std::fill(gen.begin(), gen.end(), 0);
      g = 1;
    }
  }
  // true if x was already present
  bool add(uint64_t x) {
    size_t h = (size_t)(splitmix64(x) & m);
    for (int p = 0; p < 64; p++) {
      if (gen[h] != g) {
        gen[h] = g;
        key[h] = x;
        return false;
      }
      if (key[h] == x) return true;
      h = (h + 1) & m;
    }
    return false;
  }
};

void walk_unitigs(Contigs &C) {
  uint32_t k = (uint32_t)g.k;
  int nt = n_threads();
  std::vector<std::vector<char>> sp(nt);
  std::vector<std::vector<RawU>> us(nt);
  const uint64_t MAXU = 30000000;
  static const bool dbgwalk = getenv("KM_DBGWALK") != nullptr;

  // ---- pass 1: all non-branching paths that have a start
  parallel_for_chunks(g.tab->cap, 1 << 15, [&](uint64_t lo, uint64_t hi, uint32_t t) {
    std::vector<char> &P = sp[t];
    std::vector<RawU> &U = us[t];
    std::vector<char> seq;
    seq.reserve(1 << 14);
    char kb[40];
    static thread_local SeenSet seen;
    if (seen.key.empty()) seen.init(1u << 18);
    for (uint64_t i = lo; i < lo + hi; i++) {
      uint64_t x = g.tab->key[i];
      if (!x || !g.tab->cnt[i] || g.tab->cnt[i] < g.cut) continue;
      x--;
      if (!is_start(x)) continue;
      seen.reset();
      seen.add(i);
      seq.clear();
      decode_k(x, (int)k, kb);
      seq.insert(seq.end(), kb, kb + k);
      uint64_t v = x;
      uint64_t csum = g.tab->cnt[i];
      uint64_t nk = 1;
      __atomic_fetch_or(g.tab->flag + i, 0x40, __ATOMIC_RELAXED);
      for (uint64_t steps = 0; steps < MAXU; steps++) {
        int o, ii;
        if (!strand_deg(v, &o, &ii) || o != 1) break;
        uint64_t nxt;
        int base;
        if (!uniq_ext(v, &nxt, &base)) break;
        if (nxt == x) break;  // closed the circle
        int o2, i2;
        if (!strand_deg(nxt, &o2, &i2) || i2 != 1) break;
        seq.push_back(RCH[base]);
        size_t s2 = g.tab->find(canop(nxt));
        if (s2 != K_NONE) {
          if (seen.add(s2)) break;
          csum += g.tab->cnt[s2];
          __atomic_fetch_or(g.tab->flag + s2, 0x40, __ATOMIC_RELAXED);
        }
        nk++;
        v = nxt;
      }
      if (seq.size() < k) continue;
      RawU r;
      r.off = (uint32_t)P.size();
      r.len = (uint32_t)seq.size();
      r.cov = (float)((double)csum / (double)nk);
      P.insert(P.end(), seq.begin(), seq.end());
      U.push_back(r);
    }
  });
  {
    std::atomic<uint64_t> nvis(0), nsolid(0);
    parallel_for_chunks(g.tab->cap, 1 << 18, [&](uint64_t lo, uint64_t hi, uint32_t t2) {
      uint64_t a = 0, b = 0;
      for (uint64_t i = lo; i < lo + hi; i++) {
        if (!g.tab->key[i] || !g.tab->cnt[i] || g.tab->cnt[i] < g.cut) continue;
        b++;
        if (g.tab->flag[i] & 0x40) a++;
      }
      nvis.fetch_add(a);
      nsolid.fetch_add(b);
    });
    logmsg("walk pass1: visited %llu of %llu solid k-mers",
           (unsigned long long)nvis.load(), (unsigned long long)nsolid.load());
  }

  // ---- pass 2 (serial): remaining k-mers form pure cycles; walking from the
  // lowest slot of each cycle only would need a global view, so walks are
  // serialised and mark visited as they go.
  {
    std::vector<char> &P = sp[0];
    std::vector<RawU> &U = us[0];
    std::vector<char> seq;
    seq.reserve(1 << 14);
    SeenSet seen;
    seen.init(1u << 18);
    char kb[40];
    int shown = 0;
    for (uint64_t i = 0; i < g.tab->cap; i++) {
      uint64_t x = g.tab->key[i];
      if (!x || !g.tab->cnt[i] || g.tab->cnt[i] < g.cut) continue;
      if (g.tab->flag[i] & 0x40) continue;
      x--;
      if (dbgwalk && shown < 4) {
        shown++;
        int o, ii;
        strand_deg(x, &o, &ii);
        fprintf(stderr, "LEFTOVER slot=%llu cnt=%u out=%d in=%d\n", (unsigned long long)i,
                (unsigned)g.tab->cnt[i], o, ii);
      }
      seen.reset();
      seen.add(i);
      seq.clear();
      decode_k(x, (int)k, kb);
      seq.insert(seq.end(), kb, kb + k);
      uint64_t v = x;
      uint64_t csum = g.tab->cnt[i];
      uint64_t nk = 1;
      g.tab->flag[i] |= 0x40;
      for (uint64_t steps = 0; steps < MAXU; steps++) {
        int o, ii;
        if (!strand_deg(v, &o, &ii) || o != 1) break;
        uint64_t nxt;
        int base;
        if (!uniq_ext(v, &nxt, &base)) break;
        if (nxt == x) break;
        seq.push_back(RCH[base]);
        size_t s2 = g.tab->find(canop(nxt));
        if (s2 != K_NONE) {
          if (seen.add(s2)) break;
          csum += g.tab->cnt[s2];
          g.tab->flag[s2] |= 0x40;
        }
        nk++;
        v = nxt;
      }
      if (seq.size() < k) continue;
      if (dbgwalk && shown < 6 && seq.size() > 2000) {
        shown++;
        std::string q(seq.begin(), seq.begin() + 240);
        logmsg("cycle len=%zu cov=%.1f seq=%s", seq.size(), (double)csum / nk,
               q.c_str());
      }
      RawU r;
      r.off = (uint32_t)P.size();
      r.len = (uint32_t)seq.size();
      r.cov = (float)((double)csum / (double)nk);
      P.insert(P.end(), seq.begin(), seq.end());
      U.push_back(r);
    }
  }

  uint64_t tot = 0;
  for (int t = 0; t < nt; t++) tot += us[t].size();
  std::vector<RawU> all;
  all.reserve(tot);
  for (int t = 0; t < nt; t++) {
    uint32_t base = (uint32_t)C.pool.size();
    C.pool.insert(C.pool.end(), sp[t].begin(), sp[t].end());
    for (auto &r : us[t]) {
      r.off += base;
      all.push_back(r);
    }
    std::vector<char>().swap(sp[t]);
    std::vector<RawU>().swap(us[t]);
  }
  logmsg("unitigs: %llu walked", (unsigned long long)tot);
  size_t cap = 16;
  while (cap < all.size() * 2 + 16) cap <<= 1;
  std::vector<uint64_t> ht(cap, K_EMPTY);
  size_t m = cap - 1;
  uint64_t dup = 0;
  for (size_t i = 0; i < all.size(); i++) {
    const char *s = C.pool.data() + all[i].off;
    uint64_t a = canop(encode_k(s, g.k));
    uint64_t b = canop(encode_k(s + all[i].len - g.k, g.k));
    if (b < a) std::swap(a, b);
    uint64_t sig = splitmix64(a ^ (b * 0x9e3779b97f4a7c15ULL)) | 1;
    size_t h = splitmix64(sig) & m;
    size_t p = 0;
    while (ht[h] != K_EMPTY && p < 4096) {
      if (ht[h] == sig) break;
      h = (h + 1) & m;
      p++;
    }
    if (p < 4096 && ht[h] == sig) {
      dup++;
      continue;
    }
    if (ht[h] == K_EMPTY) ht[h] = sig;
    C.off.push_back(all[i].off);
    C.len.push_back(all[i].len);
    C.cov.push_back(all[i].cov);
  }
  std::vector<uint64_t>().swap(ht);
  std::vector<RawU>().swap(all);
  logmsg("unitigs: %u kept (%llu mirror duplicates), %zu bases", C.n(),
         (unsigned long long)dup, C.pool.size());
}

// ---------------- unitig graph ----------------
struct Node {
  uint32_t off, len;
  float cov;
  uint8_t rev;
  uint8_t alive;
  uint8_t inlink;
  int32_t next;
  uint64_t sk0, ek0;
  uint64_t csk, cek;
  int32_t su[4];
  int32_t sd[4];
  uint8_t nsu, nsd;
};

struct MMap {
  std::vector<uint64_t> key;
  std::vector<int32_t> head, nxt;
  size_t mask = 0;
  void build(const std::vector<uint64_t> &keys, const std::vector<int32_t> &vals) {
    size_t cap = 16;
    while (cap < keys.size() * 13 / 10 + 16) cap <<= 1;
    key.assign(cap, K_EMPTY);
    head.assign(cap, -1);
    mask = cap - 1;
    nxt.assign(keys.size(), -1);
    for (size_t i = 0; i < keys.size(); i++) {
      size_t h = splitmix64(keys[i]) & mask;
      while (key[h] != K_EMPTY && key[h] != keys[i]) h = (h + 1) & mask;
      if (key[h] == K_EMPTY) {
        key[h] = keys[i];
        head[h] = (int32_t)i;
      } else {
        nxt[i] = head[h];
        head[h] = (int32_t)i;
      }
    }
  }
  void get(uint64_t kk, int32_t *out, int &cnt, int maxc) const {
    cnt = 0;
    if (key.empty()) return;
    size_t h = splitmix64(kk) & mask;
    while (key[h] != K_EMPTY) {
      if (key[h] == kk) {
        int32_t e = head[h];
        while (e >= 0 && cnt < maxc) {
          bool seen = false;
          for (int i = 0; i < cnt; i++)
            if (out[i] == e) {
              seen = true;
              break;
            }
          if (!seen) out[cnt++] = e;
          e = nxt[e];
        }
        return;
      }
      h = (h + 1) & mask;
    }
  }
};

static inline uint64_t rcm1(uint64_t v, int km1) { return revcomp64(v, km1); }
static inline uint64_t mir(uint64_t node) { return node ^ 1u; }

static inline void eff_ends(const Node &nd, uint64_t &s, uint64_t &e, int km1) {
  if (!nd.rev) {
    s = nd.sk0;
    e = nd.ek0;
  } else {
    s = rcm1(nd.ek0, km1);
    e = rcm1(nd.sk0, km1);
  }
}

void simplify(Contigs &C, const Args &a, uint32_t k) {
  int km1 = (int)k - 1;
  size_t n = C.n();
  std::vector<Node> N(n);
  for (size_t i = 0; i < n; i++) {
    N[i].off = C.off[i];
    N[i].len = C.len[i];
    N[i].cov = C.cov[i];
    N[i].rev = 0;
    N[i].alive = 1;
    N[i].inlink = 0;
    N[i].next = -1;
    const char *s = C.pool.data() + C.off[i];
    N[i].sk0 = encode_k(s, km1);
    N[i].ek0 = encode_k(s + C.len[i] - km1, km1);
    N[i].csk = N[i].sk0;
    N[i].cek = N[i].ek0;
    N[i].nsu = N[i].nsd = 0;
  }
  uint64_t ntip = 0, btip = 0, nbub = 0, bbub = 0, njoin = 0;
  uint64_t lostip = 0;
  MMap ms, me;
  std::vector<uint64_t> keys;
  std::vector<int32_t> vals;
  std::vector<uint32_t> heads, hd2;
  int nalive = (int)n;
  int round = 0;
  const int maxr = 60;
  for (round = 0; round < maxr; round++) {
    heads.clear();
    for (size_t i = 0; i < n; i++) {
      if (!N[i].alive || N[i].inlink) continue;
      heads.push_back((uint32_t)i);
      uint64_t s0, e0, s, e;
      eff_ends(N[i], s0, e0, km1);
      uint32_t cur = (uint32_t)i;
      int guard = 0;
      while (N[cur].next >= 0 && guard++ < 100000000) cur = (uint32_t)N[cur].next;
      eff_ends(N[cur], s, e, km1);
      N[i].csk = s0;
      N[i].cek = e;
    }
    keys.clear();
    vals.clear();
    keys.reserve(heads.size() * 2);
    vals.reserve(heads.size() * 2);
    for (uint32_t i : heads) {
      keys.push_back(N[i].csk);
      vals.push_back((int32_t)(i << 1));
      keys.push_back(rcm1(N[i].cek, km1));
      vals.push_back((int32_t)(i << 1 | 1));
    }
    ms.build(keys, vals);
    keys.clear();
    vals.clear();
    for (uint32_t i : heads) {
      keys.push_back(N[i].cek);
      vals.push_back((int32_t)(i << 1));
      keys.push_back(rcm1(N[i].csk, km1));
      vals.push_back((int32_t)(i << 1 | 1));
    }
    me.build(keys, vals);
    int cnt;
    for (uint32_t i : heads) {
      ms.get(N[i].cek, N[i].su, cnt, 4);
      N[i].nsu = (uint8_t)cnt;
      me.get(N[i].csk, N[i].sd, cnt, 4);
      N[i].nsd = (uint8_t)cnt;
    }
    auto live_succ = [&](uint32_t i) {
      int c = 0;
      for (int j = 0; j < N[i].nsu; j++) {
        uint32_t v = (uint32_t)(N[i].su[j] >> 1);
        if (N[v].alive && !N[v].inlink) c++;
      }
      return c;
    };
    auto live_pred = [&](uint32_t i) {
      int c = 0;
      for (int j = 0; j < N[i].nsd; j++) {
        uint32_t v = (uint32_t)(N[i].sd[j] >> 1);
        if (N[v].alive && !N[v].inlink) c++;
      }
      return c;
    };
    int changes = 0;
    // --- tips
    for (uint32_t i : heads) {
      if (!N[i].alive) continue;
      int ls = live_succ(i), lp = live_pred(i);
      if (ls == 0 || lp == 0) {
        if (ls == 0 && lp == 0) continue;  // isolated circle-ish: keep
        float pc = 0;
        const int32_t *arr = ls == 0 ? N[i].su : N[i].sd;
        int na = ls == 0 ? N[i].nsu : N[i].nsd;
        for (int j = 0; j < na; j++) {
          uint32_t v = (uint32_t)(arr[j] >> 1);
          if (N[v].alive) pc = std::max(pc, N[v].cov);
        }
        if (pc <= 0) continue;
        if ((N[i].len < 1000 && N[i].cov < 0.34f * pc + 0.05f) ||
            (N[i].len < 3000 && N[i].cov < 0.15f * pc + 0.05f)) {
          N[i].alive = 0;
          nalive--;
          changes++;
          ntip++;
          btip += N[i].len;
        }
      }
    }
    // --- bubbles: identical live context on both sides
    {
      std::vector<uint64_t> ka(n * 4, ~0ULL), kb(n * 4, ~0ULL);
      std::vector<uint8_t> na(n, 0), nb(n, 0);
      for (uint32_t i : heads) {
        if (!N[i].alive) continue;
        if (live_succ(i) == 0 || live_pred(i) == 0) continue;
        std::vector<uint64_t> A, B;
        for (int j = 0; j < N[i].nsd; j++) {
          uint32_t v = (uint32_t)(N[i].sd[j] >> 1);
          if (N[v].alive && !N[v].inlink) A.push_back((uint64_t)N[i].sd[j]);
        }
        for (int j = 0; j < N[i].nsu; j++) {
          uint32_t v = (uint32_t)(N[i].su[j] >> 1);
          if (N[v].alive && !N[v].inlink) B.push_back((uint64_t)N[i].su[j]);
        }
        std::sort(A.begin(), A.end());
        std::sort(B.begin(), B.end());
        std::vector<uint64_t> A2, B2;
        for (auto x : B) A2.push_back(mir(x));
        for (auto x : A) B2.push_back(mir(x));
        std::sort(A2.begin(), A2.end());
        std::sort(B2.begin(), B2.end());
        bool use_mirror = false;
        if (A2.size() != A.size()) use_mirror = A2.size() < A.size();
        else if (A2 != A) {
          use_mirror = A2 < A;
        } else if (B2.size() != B.size()) use_mirror = B2.size() < B.size();
        else use_mirror = B2 < B;
        const std::vector<uint64_t> &X = use_mirror ? A2 : A;
        const std::vector<uint64_t> &Y = use_mirror ? B2 : B;
        na[i] = (uint8_t)std::min<size_t>(4, X.size());
        nb[i] = (uint8_t)std::min<size_t>(4, Y.size());
        for (int j = 0; j < na[i]; j++) ka[i * 4 + j] = X[j];
        for (int j = 0; j < nb[i]; j++) kb[i * 4 + j] = Y[j];
      }
      size_t capp = 16;
      while (capp < heads.size() * 2 + 16) capp <<= 1;
      std::vector<uint64_t> hs(capp, K_EMPTY);
      std::vector<int32_t> best(capp, -1);
      size_t mm = capp - 1;
      for (uint32_t i : heads) {
        if (!N[i].alive || !na[i] || !nb[i]) continue;
        uint64_t h0 = 0x9e3779b97f4a7c15ULL;
        for (int j = 0; j < na[i]; j++) h0 = splitmix64(h0 ^ (ka[i * 4 + j] + 7));
        for (int j = 0; j < nb[i]; j++) h0 = splitmix64(h0 ^ (kb[i * 4 + j] + 13));
        size_t hh = splitmix64(h0) & mm;
        size_t p = 0;
        while (hs[hh] != K_EMPTY && p < 4096) {
          if (hs[hh] == h0) break;
          hh = (hh + 1) & mm;
          p++;
        }
        if (p < 4096 && hs[hh] == h0 && best[hh] >= 0) {
          uint32_t b = (uint32_t)best[hh];
          if (N[i].cov > N[b].cov) {
            if (N[b].len < 5000) {
              N[b].alive = 0;
              nalive--;
              changes++;
              nbub++;
              bbub += N[b].len;
              best[hh] = (int32_t)i;
            }
          } else if (N[i].len < 5000) {
            N[i].alive = 0;
            nalive--;
            changes++;
            nbub++;
            bbub += N[i].len;
          }
        } else if (hs[hh] == K_EMPTY) {
          hs[hh] = h0;
          best[hh] = (int32_t)i;
        }
      }
    }
    // --- unique joins
    hd2.clear();
    for (uint32_t i : heads)
      if (N[i].alive && !N[i].inlink) hd2.push_back(i);
    for (uint32_t i : hd2) {
      if (!N[i].alive || N[i].inlink || N[i].next >= 0) continue;
      if (live_succ(i) != 1) continue;
      int32_t X = -1;
      for (int j = 0; j < N[i].nsu; j++) {
        uint32_t v = (uint32_t)(N[i].su[j] >> 1);
        if (N[v].alive && !N[v].inlink) X = N[i].su[j];
      }
      if (X < 0) continue;
      uint32_t v = (uint32_t)(X >> 1);
      int s = X & 1;
      if (v == i) continue;
      if (s == 0) {
        if (live_pred(v) != 1) continue;
        int32_t back = -1;
        for (int j = 0; j < N[v].nsd; j++) {
          uint32_t u = (uint32_t)(N[v].sd[j] >> 1);
          if (N[u].alive && !N[u].inlink) back = N[v].sd[j];
        }
        if ((uint32_t)back != (uint32_t)(i << 1)) continue;
      } else {
        if (live_succ(v) != 1) continue;
        int32_t back = -1;
        for (int j = 0; j < N[v].nsu; j++) {
          uint32_t u = (uint32_t)(N[v].su[j] >> 1);
          if (N[u].alive && !N[u].inlink) back = N[v].su[j];
        }
        if ((uint32_t)back != ((uint32_t)(i << 1) | 1u)) continue;
      }
      if (s == 1) {
        std::vector<uint32_t> ch;
        uint32_t cur = v;
        int guard = 0;
        while (guard++ < 100000000) {
          ch.push_back(cur);
          if (N[cur].next < 0) break;
          cur = (uint32_t)N[cur].next;
        }
        for (uint32_t e : ch) N[e].rev ^= 1;
        std::reverse(ch.begin(), ch.end());
        for (size_t j = 0; j + 1 < ch.size(); j++) N[ch[j]].next = (int32_t)ch[j + 1];
        if (!ch.empty()) N[ch.back()].next = -1;
        v = ch.empty() ? v : ch.front();
        if (v == i) continue;
      }
      N[v].inlink = 1;
      N[i].next = (int32_t)v;
      changes++;
      njoin++;
    }
    if (!changes) break;
  }
  {
    uint64_t al = 0, dl = 0, na = 0, nd = 0;
    for (size_t i = 0; i < n; i++) {
      if (N[i].alive) { al += N[i].len; na++; } else { dl += N[i].len; nd++; }
    }
    logmsg("pre-materialise: alive %llu (%llu bp) dead %llu (%llu bp)",
           (unsigned long long)na, (unsigned long long)al, (unsigned long long)nd,
           (unsigned long long)dl);
  }
  // --- materialise
  Contigs D;
  D.pool.reserve(C.pool.size());
  std::vector<char> buf, tmp;
  for (size_t i = 0; i < n; i++) {
    if (!N[i].alive || N[i].inlink) continue;
    buf.clear();
    double csum = 0;
    uint64_t blen = 0;
    uint32_t cur = (uint32_t)i;
    int guard = 0;
    while (guard++ < 100000000) {
      Node &nd = N[cur];
      tmp.assign(C.pool.data() + nd.off, C.pool.data() + nd.off + nd.len);
      if (nd.rev) {
        std::reverse(tmp.begin(), tmp.end());
        for (auto &cc : tmp) cc = RCH[3 - b2(cc)];
      }
      if (buf.empty())
        buf.insert(buf.end(), tmp.begin(), tmp.end());
      else
        buf.insert(buf.end(), tmp.begin() + km1, tmp.end());
      csum += (double)nd.cov * nd.len;
      blen += nd.len;
      if (nd.next < 0) break;
      cur = (uint32_t)nd.next;
    }
    if (buf.size() < (size_t)k) continue;
    D.push(buf.data(), (uint32_t)buf.size(), blen ? (float)(csum / blen) : 0.f);
  }
  C = std::move(D);
  logmsg("simplify: converged in %d rounds", round);
  logmsg("simplify: %d rounds", round);
  logmsg("simplify rules: tips removed %llu (%llu bp), bubbles removed %llu (%llu bp), "
         "joins %llu",
         (unsigned long long)ntip, (unsigned long long)btip, (unsigned long long)nbub,
         (unsigned long long)bbub,
         (unsigned long long)njoin);
  logmsg("simplified: %u contigs, %zu bases (from %zu unitigs)", C.n(), C.pool.size(), n);
  (void)nalive;
  (void)a;
}

// ---------------- containment dedup ----------------
// Removes contigs whose k-mers are (almost) fully contained in longer kept
// contigs.  A 4-bit-per-item Bloom filter keeps the memory bounded.
struct Bloom64 {
  std::vector<uint64_t> b;
  size_t mask = 0;
  void init(size_t bits) {
    size_t n = 16;
    while (n < bits) n <<= 1;
    b.assign(n / 64, 0);
    mask = n - 1;
  }
  inline void hashes(uint64_t c, size_t *h) const {
    uint64_t x = splitmix64(c);
    h[0] = (size_t)(x & mask);
    h[1] = (size_t)((x >> 21) & mask);
    h[2] = (size_t)(((x >> 42) ^ (c * 0x2545F4914F6CDD1DULL)) & mask);
  }
  inline int test(uint64_t c) const {
    size_t h[3];
    hashes(c, h);
    for (int i = 0; i < 3; i++)
      if (!((b[h[i] >> 6] >> (h[i] & 63)) & 1)) return 0;
    return 1;
  }
  inline void set(uint64_t c) {
    size_t h[3];
    hashes(c, h);
    for (int i = 0; i < 3; i++) b[h[i] >> 6] |= 1ULL << (h[i] & 63);
  }
};

// ---------------- counting ----------------
static inline void add_read(const char *s, int n, int k, uint64_t km, Ktab &tab) {
  if (n < k) return;
  uint64_t f = 0, r = 0;
  int sh = 2 * k - 2;
  int i = 0;
  for (; i < k; i++) {
    int b = b2(s[i]);
    f = (f << 2) | (uint64_t)b;
    r = (r >> 2) | ((uint64_t)(3 - b) << sh);
  }
  f &= km;
  tab.add(f < r ? f : r);
  for (; i < n; i++) {
    int b = b2(s[i]);
    f = ((f << 2) | (uint64_t)b) & km;
    r = (r >> 2) | ((uint64_t)(3 - b) << sh);
    tab.add(f < r ? f : r);
  }
}

uint32_t choose_cutoff(const uint64_t *h) {
  // error peak then valley: use the first interior minimum, but stay
  // conservative (low coverage communities need cutoff 2)
  for (int i = 2; i < 20; i++) {
    if (h[i] < h[i - 1] && h[i] <= h[i + 1] && h[i - 1] > 4 * h[i] &&
        h[1] > 8 * h[i])
      return (uint32_t)i;
  }
  return 2;
}

}  // namespace

void dedup_contigs(Contigs &C, uint32_t k, double frac_thr) {
  size_t n = C.n();
  if (n < 2) return;
  uint64_t bases = C.pool.size();
  uint64_t budget = mem_budget();
  int S = 1;
  while ((double)bases / S * 0.55 > budget * 0.10 && S < 64) S *= 2;
  Bloom64 bl;
  bl.init((size_t)((double)bases / S) * 4 + 1024);
  std::vector<uint32_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(),
            [&](uint32_t x, uint32_t y) { return C.len[x] > C.len[y]; });
  std::vector<char> keep(n, 0);
  uint64_t removed = 0, rbases = 0;
  std::vector<uint64_t> samp;
  for (uint32_t ci : ord) {
    const char *s = C.at(ci);
    uint32_t L = C.len[ci];
    if (L < k) {
      keep[ci] = 1;
      continue;
    }
    samp.clear();
    for (uint32_t p = 0; p + k <= L; p += S) {
      uint64_t x = encode_k(s + p, k);
      uint64_t r = revcomp64(x, k);
      samp.push_back(x < r ? x : r);
    }
    if (samp.empty()) {
      keep[ci] = 1;
      continue;
    }
    uint64_t hit = 0;
    for (uint64_t c : samp) hit += bl.test(c);
    if ((double)hit / samp.size() >= frac_thr) {
      removed++;
      rbases += L;
      continue;
    }
    keep[ci] = 1;
    for (uint64_t c : samp) bl.set(c);
  }
  if (!removed) return;
  Contigs D;
  D.pool.reserve(C.pool.size() - rbases + 16);
  for (size_t i = 0; i < n; i++)
    if (keep[i]) D.push(C.at((uint32_t)i), C.len[(uint32_t)i], C.cov[(uint32_t)i]);
  C = std::move(D);
  logmsg("containment dedup (stride %d): removed %llu contigs (%.2f Mbp), kept %u", S,
         (unsigned long long)removed, rbases / 1e6, C.n());
}



int asm_short(const Args &a) {
  int k = a.k;
  if (k <= 0) {
    int rl = probe_read_len(a.files[0]);
    k = 31;
    if (rl > 0 && rl - 12 < k) k = (rl - 12) | 1;
    if (k < 17) k = 17;
  }
  if (k > 31) k = 31;
  if ((k & 1) == 0) k--;
  g.k = k;
  g.km = (1ULL << (2 * k)) - 1;
  uint64_t budget = mem_budget();
  logmsg("illumina mode: %zu files, k=%d, %d threads, mem budget %.1f GB",
         a.files.size(), k, n_threads(), budget / 1e9);

  // k-mer table: 8-byte key + 1-byte count per slot.  Growth is allowed only
  // while the transient old+new peak stays inside the memory budget.
  size_t maxcap = 1;
  while (maxcap * 9 < budget * 0.42 && maxcap < (1ULL << 32)) maxcap <<= 1;
  size_t initcap = 1u << 22;
  if (initcap > maxcap) initcap = maxcap;

  Ktab *tab = new Ktab();
  tab->k = k;
  tab->km = g.km;
  tab->maxcap = maxcap;
  tab->alloc(initcap);
  g.tab = tab;

  double t0 = wall_time();
  FastqSource src;
  src.start(a.files, 4096, a.trim_q);
  int nt = n_threads();
  std::vector<Batch *> group(nt);
  std::atomic<uint64_t> anreads(0), anbases(0), ankmers(0);
  uint64_t nsweep = 0, ngrow = 0;
  int dbg = getenv("KM_DBG") ? 1 : 0;
  for (;;) {
    int gn = 0;
    while (gn < nt) {
      Batch *b = src.pop();
      if (!b) break;
      group[gn++] = b;
    }
    if (gn == 0) break;
    pool().run(gn, [&](uint64_t i, uint32_t t) {
      Batch *b = group[i];
      uint64_t loc = 0;
      for (uint32_t r = 0; r < b->n(); r++) {
        uint32_t L = b->off[r + 1] - b->off[r];
        if (L >= (uint32_t)k) add_read(b->seq.data() + b->off[r], (int)L, k, g.km, *tab);
        loc += L;
      }
      anreads.fetch_add(b->n(), std::memory_order_relaxed);
      anbases.fetch_add(loc, std::memory_order_relaxed);
      src.release(b);
    });
    size_t sz = tab->size();
    if (dbg) logmsg("dbg sz=%.3fG nslot=%.3fG cap=%.3fG", sz / 1e9,
                    tab->nslot.load() / 1e9, tab->cap / 1e9);
    if (sz > (size_t)(0.55 * (double)tab->cap)) {
      size_t growpeak = (size_t)((double)tab->cap * 3 * 9);  // old + new
      if (tab->cap < maxcap && growpeak < (size_t)(budget * 0.62)) {
        Ktab *t2 = tab->grow();
        if (t2) {
          delete tab;
          tab = t2;
          g.tab = t2;
          ngrow++;
          logmsg("kmer table grew to %.1f M slots", tab->cap / 1e6);
        }
      } else {
        size_t f = tab->sweep(1);
        nsweep++;
        if (f * 40 < tab->cap) f += tab->sweep(2);
        logmsg("kmer table at cap %.2f G: swept %.1f M entries (sz %.2f G)",
               tab->cap / 1e9, f / 1e6, tab->size() / 1e9);
        if (tab->nslot.load() > (size_t)(0.80 * (double)tab->cap)) {
          double c0 = wall_time();
          size_t m = tab->compact();
          logmsg("compacted %.1f M tombstones in %.0f s", m / 1e6, wall_time() - c0);
        }
      }
    }
  }
  src.stop_producers();
  logmsg("counting: %.2f Gbases, %.2f G kmer instances, %.3f G distinct in table "
         "(cap %.2f G, %llu sweeps, %llu grows), %.0f s",
         anbases.load() / 1e9, anbases.load() / 1e9, tab->size() / 1e9, tab->cap / 1e9,
         (unsigned long long)nsweep, (unsigned long long)ngrow, wall_time() - t0);
  rss_report("after counting");

  uint64_t hist[256] = {0};
  tab->histogram(hist, 256);
  uint32_t cut = a.cutoff > 0 ? (uint32_t)a.cutoff : choose_cutoff(hist);
  uint64_t solid = 0, solidocc = 0;
  for (int i = (int)cut; i < 256; i++) {
    solid += hist[i];
    solidocc += (uint64_t)i * hist[i];
  }
  {
    std::string hs;
    for (int i = 1; i <= 24; i++) hs += std::to_string(i) + ":" + std::to_string(hist[i] / 1000) + "k ";
    logmsg("hist: %s", hs.c_str());
  }
  uint64_t inst = 0, inst_solid = 0;
  for (int i = 1; i < 256; i++) inst += (uint64_t)i * hist[i];
  logmsg("cutoff=%u distinct_solid=%.3f G mean_kmer_cov=%.2f inst=%.2f G solid_inst=%.2f G",
         cut, solid / 1e9, solid ? (double)solidocc / (double)solid : 0.0, inst / 1e9,
         solidocc / 1e9);
  g.cut = cut;

  tab->flag = (uint8_t *)xcalloc(tab->cap, 1);
  Contigs C;
  walk_unitigs(C);
  rss_report("after unitigs");
  free(tab->flag);
  tab->flag = nullptr;
  tab->destroy();
  delete tab;
  if (C.n() == 0) {
    logmsg("no unitigs found");
    FILE *f = fopen(a.out.c_str(), "w");
    if (f) fclose(f);
    return 1;
  }
  simplify(C, a, (uint32_t)k);
  rss_report("after simplify");
  {
    int dk = getenv("KM_DEDUP_K") ? atoi(getenv("KM_DEDUP_K")) : (int)k;
    double dt = getenv("KM_DEDUP_THR") ? atof(getenv("KM_DEDUP_THR")) : 0.85;
    dedup_contigs(C, (uint32_t)dk, dt);
  }

  Contigs SC;
  if (a.scaffold && a.files.size() == 2) scaffolding(a, C, SC);
  Contigs &F = (a.scaffold && a.files.size() == 2 && SC.n() > 0) ? SC : C;

  FastaWriter w;
  if (!w.ok(a.out.c_str())) return 2;
  char nm[96];
  uint64_t tot = 0;
  uint32_t kept = 0;
  std::vector<uint32_t> order(F.n());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&](uint32_t x, uint32_t y) { return F.len[x] > F.len[y]; });
  for (uint32_t oi : order) {
    if (F.len[oi] < (uint32_t)a.min_ctg) continue;
    snprintf(nm, sizeof nm, "kmeta_%llu_len_%u_cov_%.2f", (unsigned long long)kept,
             F.len[oi], F.cov[oi]);
    w.seq(nm, F.at(oi), F.len[oi]);
    tot += F.len[oi];
    kept++;
  }
  w.close();
  logmsg("output: %u contigs >= %d bp, %.2f Mbp (%.2f Mbp before filtering), %.0f s",
         kept, a.min_ctg, tot / 1e6, F.pool.size() / 1e6, wall_time() - t0);
  rss_report("final");
  return kept ? 0 : 1;
}
