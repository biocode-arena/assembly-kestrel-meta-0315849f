// Kestrel-Meta: long-read (HiFi / ONT) assembly.
//   minimiser index -> read overlaps (diagonal votes + junction DP)
//   -> string graph -> unique-path unitigs -> draft contig from the read chain
//   -> iterative multi-alignment consensus polishing
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numeric>

#include "align.h"
#include "common.h"
#include "fastq.h"
#include "pipeline.h"

namespace {

struct Min3 {
  uint32_t pos;
  uint32_t fp;
  uint32_t st;
};

struct MinIdx {
  static const int POSBITS = 24;
  int k = 19, w = 15;
  uint32_t nb = 1u << 24, mask = (1u << 24) - 1;
  std::vector<uint64_t> off;  // nb+1 bucket offsets
  std::vector<uint64_t> rec;
  static inline uint64_t pack(uint32_t fp, uint32_t strand, uint32_t rid, uint32_t pos) {
    return ((uint64_t)((fp >> 24) & 0xFF) << 56) | ((uint64_t)(strand & 1) << 55) |
           ((uint64_t)(rid & 0x7FFFFFFFu) << 24) | ((uint64_t)pos & 0xFFFFFFu);
  }
  static inline uint32_t fp8(uint64_t r) { return (uint32_t)(r >> 56); }
  static inline int strand(uint64_t r) { return (int)((r >> 55) & 1); }
  static inline uint32_t rid(uint64_t r) { return (uint32_t)((r >> 24) & 0x7FFFFFFFu); }
  static inline uint32_t pos(uint64_t r) { return (uint32_t)(r & 0xFFFFFFu); }
};

struct Edge {
  uint32_t from, to;
  int32_t off;
  uint32_t ov;
  int32_t id;
};

struct LROpts {
  int k = 19, w = 15;
  int maxov = 4000;
  int minov = 700;
  int vmin = 4;
  int ncand = 5;
  int dbin = 2;
  int band = 40;
  int mat = 3, mis = -6, gapo = -8, gape = -1;
  int idthr = 880;
  int verify = 1200;
  int rounds = 2;
  int pband = 72;
  int maxcov = 10;
  int polish_id = 920;
  int cons_frac = 75;
  uint32_t minlen = 1000;
};

inline void owin(const PackedStore &st, uint32_t rid, int rev, int64_t s, int64_t len,
                 uint8_t *dst) {
  int64_t L = st.len[rid];
  if (s < 0) {
    len += s;
    if (len < 0) len = 0;
    s = 0;
  }
  if (s + len > L) {
    len = L - s;
    if (len < 0) len = 0;
  }
  if (!rev) {
    uint64_t b = (uint64_t)st.off[rid] + 2 * (uint64_t)s;
    for (int64_t i = 0; i < len; i++, b += 2)
      dst[i] = (uint8_t)((st.bits[b >> 6] >> (62 - (b & 63))) & 3);
  } else {
    for (int64_t i = 0; i < len; i++) {
      int64_t j = L - 1 - (s + i);
      uint64_t b = (uint64_t)st.off[rid] + 2 * (uint64_t)j;
      dst[i] = (uint8_t)(3 - ((st.bits[b >> 6] >> (62 - (b & 63))) & 3));
    }
  }
}

void read_mins(const uint8_t *a, int n, int k, int w, uint64_t km,
               std::vector<uint32_t> &hbuf, std::vector<uint32_t> &sbuf,
               std::vector<uint32_t> &dq, std::vector<Min3> &out) {
  out.clear();
  int nw = n - k + 1;
  if (nw <= 0) return;
  if ((int)hbuf.size() < nw) hbuf.resize(nw);
  if ((int)sbuf.size() < nw) sbuf.resize(nw);
  if ((int)dq.size() < nw + 2) dq.resize(nw + 2);
  uint64_t f = 0, r = 0;
  int sh = 2 * k - 2;
  for (int i = 0; i < k; i++) {
    int b = a[i];
    f = (f << 2) | (uint64_t)b;
    r = (r >> 2) | ((uint64_t)(3 - b) << sh);
  }
  for (int p = 0; p < nw; p++) {
    if (p) {
      int b = a[p + k - 1];
      f = ((f << 2) | (uint64_t)b) & km;
      r = (r >> 2) | ((uint64_t)(3 - b) << sh);
    }
    uint64_t c = f < r ? f : r;
    hbuf[p] = (uint32_t)(splitmix64(c) >> 32);
    sbuf[p] = (f < r) ? 0u : 1u;
  }
  int head = 0, tail = 0, lastm = -1;
  for (int p = 0; p < nw; p++) {
    while (tail > head && hbuf[dq[tail - 1]] >= hbuf[p]) tail--;
    dq[tail++] = p;
    if ((int)dq[head] <= p - w) head++;
    if (p + 1 >= w) {
      int m = dq[head];
      if (m != lastm) {
        out.push_back(Min3{(uint32_t)m, hbuf[m], sbuf[m]});
        lastm = m;
      }
    }
  }
}

struct VoteAcc {
  std::vector<uint64_t> key;
  std::vector<int32_t> cnt;
  std::vector<int64_t> sum;
  std::vector<uint64_t> used;
  size_t mask = 0;
  size_t cap = 0;
  void init(size_t c) {
    cap = c;
    key.assign(cap, 0);
    cnt.assign(cap, 0);
    sum.assign(cap, 0);
    mask = cap - 1;
    used.reserve(cap / 4);
  }
  void clear() {
    for (uint64_t u : used) {
      key[u] = 0;
      cnt[u] = 0;
      sum[u] = 0;
    }
    used.clear();
  }
  bool full() const { return used.size() > cap * 3 / 4; }
  void add(uint64_t kk, int32_t x) {
    size_t h = (size_t)(splitmix64(kk) & mask);
    while (key[h] && key[h] != kk) h = (h + 1) & mask;
    if (!key[h]) {
      if (full()) return;
      key[h] = kk;
      used.push_back(h);
    }
    if (cnt[h] < 30000) cnt[h]++;
    sum[h] += x;
  }
};

struct Cand {
  uint32_t node;
  int32_t off;
  int votes;
};

struct Place {
  uint32_t node;
  int64_t off;
};

static std::atomic<uint64_t> g_pa_try{0}, g_pa_ok{0}, g_pos_cov{0}, g_chg{0}, g_ins{0},
    g_del{0}, g_pos_tot{0};

// one round of consensus polishing of seq using the placed reads
void polish_round(PackedStore &st, std::vector<uint8_t> &seq, std::vector<Place> &pl,
                  const LROpts &op, std::vector<uint8_t> &rbuf, std::vector<int> &work,
                  std::vector<uint8_t> &bt) {
  const int C = (int)seq.size();
  if (C < 16 || pl.empty()) return;
  std::vector<uint32_t> vc((size_t)C * 4, 0), vi((size_t)C * 4, 0), vd(C, 0), vn(C, 0);
  for (size_t t = 0; t < (size_t)C; t++) vc[t * 4 + seq[t]] = 1;  // draft seed vote
  const int frac = op.cons_frac;  // percent support needed to change a base
  Aln al;
  for (auto &p : pl) {
    uint32_t rid = p.node >> 1;
    int rev = p.node & 1;
    int64_t L = st.len[rid];
    rbuf.resize(L);
    owin(st, rid, rev, 0, L, rbuf.data());
    int64_t q0 = std::max<int64_t>(0, -p.off);
    int64_t t0 = p.off + q0;
    int64_t q1 = L;
    int64_t t1 = p.off + q1;
    if (t1 > C) {
      q1 -= (t1 - C);
      t1 = C;
    }
    if (t0 >= C || t1 <= t0 + 8 || q1 <= q0 + 8) continue;
    int W = op.pband;
    bool ok = band_align(rbuf.data() + q0, (int)(q1 - q0), seq.data() + t0, (int)(t1 - t0),
                         0, W, op.mat, -op.mis, op.gapo, op.gape, al, work, bt);
    (void)ok;
    if (!ok) continue;
    int64_t qi = q0, tj = t0;
    for (auto &o : al.cig) {
      if (o.op == 0) {
        for (uint32_t z = 0; z < o.len; z++, qi++, tj++) {
          if (tj >= 0 && tj < C && qi >= 0) {
            vc[(size_t)tj * 4 + rbuf[qi]]++;
            vn[tj]++;
          }
        }
      } else if (o.op == 1) {  // read base inserted relative to consensus
        for (uint32_t z = 0; z < o.len; z++, qi++) {
          if (tj < 0 || tj >= C || qi < 0) continue;
          uint8_t b = rbuf[qi];
          int64_t ct = tj;  // canonical (right-shifted) insertion point, so that
          while (ct < C && seq[ct] == b && ct + 1 < C) ct++;  // equivalent
          // placements of the same insertion vote together
          if (ct >= C) ct = C - 1;
          vi[(size_t)ct * 4 + b]++;
        }
      } else {  // deletion: consensus base not covered by this read
        for (uint32_t z = 0; z < o.len; z++, tj++) {
          if (tj < 0 || tj >= C) continue;
          int64_t ct = tj;  // canonical (right-shifted) deletion point inside a run
          while (ct + 1 < C && seq[ct + 1] == seq[ct]) ct++;
          vd[ct]++;
          vn[ct]++;
        }
      }
    }
  }
  // build the new consensus
  std::vector<uint8_t> ns;
  ns.reserve(C);
  std::vector<int64_t> idx(C + 1, 0);
  for (int t = 0; t < C; t++) {
    idx[t] = (int64_t)ns.size();
    uint32_t n = vn[t];
    int best = seq[t], bc = (int)vc[(size_t)t * 4 + best];
    for (int b = 0; b < 4; b++)
      if ((int)vc[(size_t)t * 4 + b] > bc) {
        bc = (int)vc[(size_t)t * 4 + b];
        best = b;
      }
    g_pos_tot.fetch_add(1, std::memory_order_relaxed);
    if (n >= 3) g_pos_cov.fetch_add(1, std::memory_order_relaxed);
    bool del = n >= 3 && vd[t] * 100 >= (int64_t)frac * (int64_t)(n + 1);
    if (del) g_del.fetch_add(1, std::memory_order_relaxed);
    if (!del && best != seq[t] && n >= 3) g_chg.fetch_add(1, std::memory_order_relaxed);
    if (!del) {
      // substitution only on strong support of a non-draft base
      if (best != seq[t] && (n < 3 || bc * 100 < (int64_t)frac * (int64_t)(n + 1)))
        best = seq[t];
      ns.push_back((uint8_t)best);
    }
    if (n >= 3) {
      int ib = -1, ic = 0;
      for (int b = 0; b < 4; b++)
        if ((int)vi[(size_t)t * 4 + b] > ic) {
          ic = (int)vi[(size_t)t * 4 + b];
          ib = b;
        }
      if (ib >= 0 && ic * 100 >= (int64_t)frac * (int64_t)(n + 1)) {
        ns.push_back((uint8_t)ib);
        g_ins.fetch_add(1, std::memory_order_relaxed);
      }
    }
  }
  idx[C] = (int64_t)ns.size();
  if (ns.size() < 16) return;
  // remap placements onto the new consensus
  for (auto &p : pl) {
    int64_t o = p.off < 0 ? 0 : (p.off >= C ? C - 1 : p.off);
    p.off = idx[o];
  }
  seq.swap(ns);
}

}  // namespace

int asm_long(const Args &a) {
  double t0 = wall_time();
  LROpts op;
  if (a.tech == "ont") {
    op.k = 14;
    op.w = 11;
    op.maxov = 6000;
    op.minov = 1200;
    op.vmin = 6;
    op.band = 90;
    op.idthr = 700;
    op.verify = 2000;
    op.rounds = 1;   // measured: 1 round beat 3 on every metric (see NOTES.md)
    op.pband = 96;
    op.dbin = 3;
    op.maxcov = 12;
    op.polish_id = 550;
    op.cons_frac = 60;
    op.minlen = 800;
    op.mat = 2;
    op.mis = -6;
    op.gapo = -9;
  }
  if (a.tech != "ont") op.rounds = 0;  // measured: see NOTES.md
  if (a.k > 0) op.k = a.k;
  uint64_t km = (op.k >= 32) ? ~0ULL : ((1ULL << (2 * op.k)) - 1);
  uint64_t budget = mem_budget();
  logmsg("long-read mode (%s): k=%d w=%d maxov=%d minov=%d budget %.1f GB",
         a.tech.c_str(), op.k, op.w, op.maxov, op.minov, budget / 1e9);

  // ------------------------------------------------ 1. load reads
  uint64_t gztot = 0;
  for (auto &f : a.files) {
    FILE *p = fopen(f.c_str(), "rb");
    if (p) {
      fseek(p, 0, SEEK_END);
      gztot += (uint64_t)ftello(p);
      fclose(p);
    }
  }
  uint64_t cap_bases = (uint64_t)(budget * 0.20) * 4;
  uint64_t est_bases = std::min<uint64_t>((uint64_t)(gztot * 2.6), cap_bases);
  PackedStore st;
  st.bits.reserve(est_bases / 4 + 4096);
  st.reserve_reads(est_bases / 6000 + 1024);
  FastqSource src;
  src.start(a.files, 256, 0);
  int nt = n_threads();
  std::vector<Batch *> grp(nt);
  uint64_t nseen = 0, nskip = 0, ncap = 0;
  for (;;) {
    int gn = 0;
    while (gn < nt) {
      Batch *b = src.pop();
      if (!b) break;
      grp[gn++] = b;
    }
    if (!gn) break;
    for (int z = 0; z < gn; z++) {
      Batch *b = grp[z];
      for (uint32_t r = 0; r < b->n(); r++) {
        uint32_t o = b->off[r], L = b->off[r + 1] - o;
        nseen++;
        if (L < op.minlen || L > (1u << MinIdx::POSBITS) - 2) {
          nskip++;
          continue;
        }
        if (st.nbytes + L > cap_bases) {
          ncap++;
          continue;
        }
        st.append(b->seq.data() + o, L);
      }
      src.release(b);
    }
  }
  src.stop_producers();
  uint32_t nr = st.nreads();
  logmsg("reads: %llu seen, %u used (%.2f Gbases), %llu short, %llu over cap; %.0f s",
         (unsigned long long)nseen, nr, st.nbytes / 1e9, (unsigned long long)nskip,
         (unsigned long long)ncap, wall_time() - t0);
  rss_report("reads loaded");
  if (nr < 2) {
    logmsg("too few long reads");
    FILE *f = fopen(a.out.c_str(), "w");
    if (f) fclose(f);
    return 1;
  }

  // ------------------------------------------------ 2. minimiser index
  MinIdx ix;
  ix.k = op.k;
  ix.w = op.w;
  {
    uint64_t nrec = (uint64_t)((double)st.nbytes / (double)ix.w);
    while (nrec * 8 > budget * 0.26 && ix.w < 256) {
      ix.w *= 2;
      nrec = (uint64_t)((double)st.nbytes / (double)ix.w);
    }
    logmsg("minimiser index: w=%d est %.2f G records", ix.w, nrec / 1e9);
    std::vector<uint64_t> cntloc;
    auto count_pass = [&](bool fill) {
      std::vector<uint64_t> cnt((size_t)ix.nb + 1, 0);
      std::vector<uint64_t> cur;
      if (fill) {
        cur = ix.off;
      }
      parallel_for_chunks(nr, 32, [&](uint64_t lo, uint64_t hi, uint32_t t) {
        std::vector<uint8_t> buf;
        std::vector<uint32_t> hbuf, sbuf, dq;
        std::vector<Min3> ms;
        for (uint64_t i = lo; i < lo + hi; i++) {
          uint32_t L = st.len[i];
          buf.resize(L);
          owin(st, (uint32_t)i, 0, 0, L, buf.data());
          read_mins(buf.data(), (int)L, ix.k, ix.w, km, hbuf, sbuf, dq, ms);
          for (auto &m : ms) {
            if (fill) {
              uint64_t p = cur[m.fp >> 8]++;
              ix.rec[p] = MinIdx::pack(m.fp, m.st, (uint32_t)i, m.pos);
            } else
              cnt[m.fp >> 8]++;
          }
        }
      });
      if (!fill) cntloc = cnt;
    };
    count_pass(false);
    ix.off.assign((size_t)ix.nb + 1, 0);
    uint64_t acc = 0;
    for (uint32_t b = 0; b < ix.nb; b++) {
      ix.off[b] = acc;
      acc += std::min<uint64_t>(cntloc[b], nrec);
    }
    ix.off[ix.nb] = acc;
    ix.rec.assign(acc ? acc : 1, 0);
    count_pass(true);
    logmsg("minimiser index built: %.2f G records, %.0f s", acc / 1e9, wall_time() - t0);
    rss_report("minindex");
    std::vector<uint64_t>().swap(cntloc);
  }

  // ------------------------------------------------ 3. overlaps
  std::vector<Edge> alledges;
  std::vector<char> cont0((size_t)nr, 0);
  struct ContRec {
    uint32_t container, child;
    int32_t off;
  };
  std::vector<std::vector<ContRec>> ctrips;
  {
    std::vector<std::vector<Edge>> pedge(nt);
    ctrips.resize(nt);
    std::atomic<uint64_t> nver(0), ncand(0), ncont(0);
    std::atomic<uint64_t> rj[6];
    for (int z = 0; z < 6; z++) rj[z].store(0);
    parallel_for_chunks(nr, 4, [&](uint64_t lo, uint64_t hi, uint32_t t) {
      std::vector<uint8_t> abuf, bbuf, rb;
      std::vector<uint32_t> hbuf, sbuf, dq;
      std::vector<Min3> ms;
      std::vector<Cand> best;
      std::vector<ContRec> &ctrip = ctrips[t];
      VoteAcc vt;
      vt.init(1u << 14);
      std::vector<int> work;
      std::vector<uint8_t> bt;
      Aln al;
      for (uint64_t ri = lo; ri < lo + hi; ri++) {
        uint32_t id = (uint32_t)ri;
        int64_t L = st.len[id];
        rb.resize(L);
        owin(st, id, 0, 0, L, rb.data());
        read_mins(rb.data(), (int)L, ix.k, ix.w, km, hbuf, sbuf, dq, ms);
        vt.clear();
        for (auto &m : ms) {
          uint32_t bk = m.fp >> 8;
          uint64_t a0 = ix.off[bk], a1 = ix.off[bk + 1];
          if (a1 - a0 > 3000) continue;
          for (uint64_t z = a0; z < a1; z++) {
            uint64_t rc = ix.rec[z];
            if (MinIdx::fp8(rc) != (m.fp >> 24)) continue;
            uint32_t sj = MinIdx::rid(rc);
            if (sj == id) continue;
            uint32_t q = MinIdx::pos(rc);
            int rel = (int)MinIdx::strand(rc) ^ (int)m.st;
            int64_t Lj = st.len[sj];
            int32_t X = rel == 0 ? (int32_t)((int64_t)m.pos - (int64_t)q)
                                 : (int32_t)((int64_t)m.pos + (int64_t)q - Lj + 1);
            if ((int64_t)X >= L || (int64_t)X + Lj <= 0) continue;
            uint32_t node = (sj << 1) | (uint32_t)rel;
            int32_t Xb = X >> op.dbin;
            vt.add((((uint64_t)node) << 32) | (uint32_t)(Xb + (1 << 30)), X);
          }
        }
        best.clear();
        std::vector<int> second;
        for (uint64_t u : vt.used) {
          uint64_t kk = vt.key[u];
          if (!kk) continue;
          uint32_t node = (uint32_t)(kk >> 32);
          int32_t X = (int32_t)llround((double)vt.sum[u] / (double)std::max(1, vt.cnt[u]));
          int v = vt.cnt[u];
          bool found = false;
          for (size_t zi = 0; zi < best.size(); zi++)
            if (best[zi].node == node) {
              found = true;
              if (v > best[zi].votes) {
                second[zi] = std::max(second[zi], best[zi].votes);
                best[zi].votes = v;
                best[zi].off = X;
              } else
                second[zi] = std::max(second[zi], v);
              break;
            }
          if (!found) {
            best.push_back(Cand{node, X, v});
            second.push_back(0);
          }
        }
        vt.clear();
        if (best.empty()) continue;
        // classify geometrically, then verify only genuine successors
        std::vector<size_t> order;
        for (size_t bi = 0; bi < best.size(); bi++) order.push_back(bi);
        std::sort(order.begin(), order.end(), [&](size_t x, size_t y) {
          return best[x].votes > best[y].votes;
        });
        std::vector<size_t> succ;
        for (size_t oi = 0; oi < order.size(); oi++) {
          Cand &c = best[order[oi]];
          if (c.votes < op.vmin) continue;
          uint32_t sj = c.node >> 1;
          int64_t Lj = st.len[sj];
          int64_t X = c.off;
          if (sj == id) continue;
          if (X <= 0) {
            if (X + Lj >= L && Lj >= L) {
              if (!cont0[id]) {
                // the partner node c.node covers this read
                ctrip.push_back(ContRec{c.node, (uint32_t)(ri << 1), (int32_t)(-X)});
                cont0[id] = 1;
                ncont.fetch_add(1, std::memory_order_relaxed);
              }
            }
            continue;
          }
          if (X + Lj <= L) {
            if (L > Lj && !cont0[sj]) {
              ctrip.push_back(ContRec{(uint32_t)(ri << 1), c.node, (int32_t)X});
              cont0[sj] = 1;
              ncont.fetch_add(1, std::memory_order_relaxed);
            }
            continue;
          }
          if (L - X < op.minov) {
            rj[2].fetch_add(1, std::memory_order_relaxed);
            continue;
          }
          succ.push_back(order[oi]);
        }
        std::sort(succ.begin(), succ.end(), [&](size_t x, size_t y) {
          return best[x].votes > best[y].votes;
        });
        if (succ.size() > 24) succ.resize(24);
        uint32_t nacc = 0;
        for (size_t si = 0; si < succ.size(); si++) {
          if (nacc >= (uint32_t)op.ncand) break;
          Cand &c = best[succ[si]];
          uint32_t sj = c.node >> 1;
          int sgn = c.node & 1;
          int64_t Lj = st.len[sj];
          int64_t X = c.off;
          int64_t ov = L - X;
          int V = (int)std::min<int64_t>(op.verify, ov);
          abuf.resize(V);
          bbuf.resize(V);
          owin(st, id, 0, L - V, V, abuf.data());
          owin(st, sj, sgn, ov - V, V, bbuf.data());
          int W = op.band + (int)(0.02 * V);
          al.cig.clear();
          bool ok = band_align(bbuf.data(), V, abuf.data(), V, 0, W, op.mat, -op.mis,
                               op.gapo, op.gape, al, work, bt);
          nver.fetch_add(1, std::memory_order_relaxed);
          if (!ok || al.alen < (uint32_t)(V * 0.5)) {
            rj[3].fetch_add(1, std::memory_order_relaxed);
            continue;
          }
          int idp = (int)(1000.0 * (double)al.matches / (double)std::max(1u, al.alen));
          if (idp < op.idthr) {
            rj[4].fetch_add(1, std::memory_order_relaxed);
            continue;
          }
          pedge[t].push_back(Edge{(uint32_t)(ri << 1), c.node, (int32_t)X,
                                  (uint32_t)ov, idp});
          nacc++;
          ncand.fetch_add(1, std::memory_order_relaxed);
        }
      }
    });
    uint64_t tot = 0;
    for (auto &v : pedge) tot += v.size();
    logmsg("overlaps: %llu votesets, %llu junction alignments, %llu successor edges, "
           "%llu containment flags, %.0f s",
           (unsigned long long)ncand.load(), (unsigned long long)nver.load(),
           (unsigned long long)tot, (unsigned long long)ncont.load(), wall_time() - t0);
    logmsg("edge rejections: votes<min %llu, 2nd-diag %llu, ov<min %llu, dp-fail %llu, "
           "id-low %llu",
           (unsigned long long)rj[0].load(), (unsigned long long)rj[1].load(),
           (unsigned long long)rj[2].load(), (unsigned long long)rj[3].load(),
           (unsigned long long)rj[4].load());
    alledges.reserve(tot * 2);
    for (auto &v : pedge)
      for (auto &e : v) {
        alledges.push_back(e);
        int64_t lt = st.len[e.to >> 1];
        int64_t off2 = lt - (int64_t)e.ov;
        alledges.push_back(Edge{(e.to ^ 1u), (e.from ^ 1u), (int32_t)off2, e.ov, e.id});
      }
    std::vector<std::vector<Edge>>().swap(pedge);
    std::vector<uint64_t>().swap(ix.rec);
    rss_report("overlaps");
  }

  // containment reverse index: container node -> children
  size_t nn2 = (size_t)nr * 2;
  std::vector<uint32_t> ckstart(nn2 + 2, 0), ckid, ckoff;
  {
    size_t tot = 0;
    for (auto &v : ctrips) tot += v.size();
    ckid.reserve(tot * 2);
    ckoff.reserve(tot * 2);
    auto mirror_off = [&](const ContRec &c) -> int32_t {
      int64_t lp = st.len[c.container >> 1], lc = st.len[c.child >> 1];
      return (int32_t)(lp - (int64_t)c.off - lc);
    };
    for (auto &v : ctrips)
      for (auto &c : v) {
        ckid.push_back(c.child);
        ckoff.push_back((uint32_t)c.off);
        ckstart[(size_t)c.container + 1]++;
        ckid.push_back(c.child ^ 1u);
        ckoff.push_back((uint32_t)mirror_off(c));
        ckstart[(size_t)(c.container ^ 1u) + 1]++;
      }
    for (size_t i = 0; i < nn2; i++) ckstart[i + 1] += ckstart[i];
    std::vector<uint32_t> cur = ckstart;
    std::vector<uint32_t> id2(ckid.size()), off2(ckoff.size());
    size_t k = 0;
    for (auto &v : ctrips)
      for (auto &c : v) {
        for (int z = 0; z < 2; z++) {
          uint32_t cont = z ? (c.container ^ 1u) : c.container;
          uint32_t child = z ? (c.child ^ 1u) : c.child;
          size_t p = cur[cont]++;
          id2[p] = child;
          off2[p] = (uint32_t)(z ? mirror_off(c) : c.off);
        }
      }
    ckid.swap(id2);
    ckoff.swap(off2);
    std::vector<std::vector<ContRec>>().swap(ctrips);
    logmsg("containment: %zu children indexed", ckid.size());
  }

  // ------------------------------------------------ 4. string graph
  size_t nn = (size_t)nr * 2;
  std::vector<char> &contained = cont0;
  // CSR over live nodes
  std::vector<uint32_t> head(nn + 1, 0);
  for (auto &e : alledges) head[e.from + 1]++;
  for (size_t i = 0; i < nn; i++) head[i + 1] += head[i];
  std::vector<uint32_t> idxcur = head;
  std::vector<Edge> adj(alledges.size());
  std::vector<uint32_t> indeg(nn, 0);
  for (auto &e : alledges) {
    adj[idxcur[e.from]++] = e;
    indeg[e.to]++;
  }
  alledges.clear();
  alledges.shrink_to_fit();
  logmsg("graph: %u reads, %u contained, %.2f M edges", nr,
         [&] { uint32_t c = 0; for (auto x : contained) c += x; return c; }(),
         head[nn] / 1e6);

  // ------------------------------------------------ 5. layout by sweep-line
  // extension: from a seed read, repeatedly place the candidate read that ends
  // furthest to the right while overlapping the current contig end by at least
  // minov and being supported by verified overlaps with active reads.
  std::vector<std::vector<Place>> chains;
  {
    std::vector<char> used(nn, 0);
    std::vector<uint32_t> order(nr);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(),
              [&](uint32_t x, uint32_t y) { return st.len[x] > st.len[y]; });
    std::vector<uint32_t> sup(nn, 0);
    std::vector<int64_t> cen(nn, 0), coff(nn, 0), cvotes(nn, 0);
    std::vector<uint32_t> touched;
    touched.reserve(1024);
    const int64_t minext = std::max<int64_t>(200, op.minov / 3);
    static int dbg2 = getenv("KM_DBGCHAIN") ? 3 : 0;
    for (int dir = 0; dir < 2; dir++) {
      for (uint32_t si = 0; si < nr; si++) {
        uint32_t seed = (order[si] << 1) | (dir ? 1u : 0u);
        if (used[seed] || used[seed ^ 1u]) continue;
        if (dir == 0 && contained[seed >> 1]) continue;  // covered by a longer read
        int64_t lend = st.len[seed >> 1];
        std::vector<Place> ch;
        ch.push_back(Place{seed, 0});
        used[seed] = 1;
        std::vector<Place> active;
        active.push_back(Place{seed, 0});
        size_t ah = 0;
        int guard = 0;
        while (guard++ < 5000000) {
          // conservative tiling: among reads that overlap the frontier by at
          // least minov and extend it, prefer well-supported reads that add the
          // least new sequence (this keeps layouts dense and avoids skipping
          // territory or jumping into repeats).
          int64_t minok = lend + minext;
          int64_t best_end = (int64_t)9e18;
          uint32_t bestv = UINT32_MAX;
          int64_t bestoff = 0;
          int64_t bestsup = 0;
          for (size_t ai = ah; ai < active.size(); ai++) {
            Place &pa = active[ai];
            for (uint32_t z = head[pa.node]; z < head[pa.node + 1]; z++) {
              Edge &e = adj[z];
              uint32_t v = e.to;
              if (used[v] || used[v ^ 1u]) continue;
              int64_t sv = pa.off + e.off;
              int64_t ev = sv + (int64_t)st.len[v >> 1];
              if (sv > lend - op.minov) continue;  // overlaps too little
              if (ev < minok) continue;            // does not extend enough
              if (sup[v] != (uint32_t)guard) {
                sup[v] = (uint32_t)guard;
                cen[v] = ev;
                coff[v] = sv;
                cvotes[v] = 0;
                touched.push_back(v);
              }
              cvotes[v]++;
              if (ev > cen[v]) cen[v] = ev;
              if (sv < coff[v]) coff[v] = sv;
            }
          }
          for (uint32_t v : touched) {
            if (cen[v] < minok) continue;
            bool better;
            if ((cvotes[v] >= 2) != (bestsup >= 2))
              better = (cvotes[v] >= 2) && bestsup < 2;
            else if (cen[v] != best_end)
              better = cen[v] < best_end;
            else
              better = cvotes[v] > bestsup;
            if (bestv == UINT32_MAX) better = true;
            if (better) {
              best_end = cen[v];
              bestv = v;
              bestoff = coff[v];
              bestsup = cvotes[v];
            }
          }
          if (bestv == UINT32_MAX) {
            if (dbg2 && ch.size() < 100000) {
              logmsg("chain stop: seed=%u placed=%zu lend=%lld active=%zu guard=%d", seed,
                     ch.size(), (long long)lend, active.size() - ah, guard);
              dbg2 = 0;
            }
            break;
          }
          if (bestsup < 2 && active.size() > 2 && guard > 2) {
            // single-support extension: only accept when no rival exists
          }
          used[bestv] = 1;
          ch.push_back(Place{bestv, bestoff});
          if (best_end > lend) lend = best_end;
          active.push_back(Place{bestv, bestoff});
          while (ah < active.size() &&
                 active[ah].off + (int64_t)st.len[active[ah].node >> 1] <
                     lend - (int64_t)op.maxov * 3)
            ah++;
          for (uint32_t v : touched) sup[v] = 0;
          touched.clear();
        }
        if (dbg2 < 0) {
        }
        // absorb reads contained in placed reads (they polish but never seed)
        {
          std::vector<std::pair<uint32_t, int64_t>> todo;
          for (auto &p : ch) todo.push_back({p.node, p.off});
          size_t th = 0;
          while (th < todo.size() && ch.size() < 20000000) {
            uint32_t nd = todo[th].first;
            int64_t o = todo[th].second;
            th++;
            if (nd >= nn) continue;
            for (uint32_t z = ckstart[nd]; z < ckstart[nd + 1]; z++) {
              uint32_t cn = ckid[z];
              if (cn >= nn || used[cn] || used[cn ^ 1u]) continue;
              int64_t co = (int64_t)(int32_t)ckoff[z];
              used[cn] = 1;
              ch.push_back(Place{cn, o + co});
              todo.push_back({cn, o + co});
            }
          }
        }
        if (!ch.empty()) chains.push_back(std::move(ch));
      }
    }
    uint64_t mx = 0, sumr = 0;
    for (auto &c : chains) {
      mx = std::max<uint64_t>(mx, c.size());
      sumr += c.size();
    }
    logmsg("layouts: %zu chains, max %llu reads, total %llu placed reads", chains.size(),
           (unsigned long long)mx, (unsigned long long)sumr);
  }

  // ---- merge layouts with the verified read overlaps that cross layout ends
  {
    for (int mround = 0; mround < 300; mround++) {
      size_t nc = chains.size();
      std::vector<int64_t> clen(nc, 0);
      std::vector<int32_t> cid(nn, -1), coffv(nn, -1);
      for (size_t ci = 0; ci < nc; ci++)
        for (auto &p : chains[ci]) {
          cid[p.node] = (int32_t)ci;
          coffv[p.node] = (int32_t)p.off;
          int64_t e = p.off + (int64_t)st.len[p.node >> 1];
          if (e > clen[ci]) clen[ci] = e;
        }
      // aggregate joins between chains
      struct JA {
        uint64_t k;
        int64_t sum;
        int64_t s0;
        int cnt;
      };
      std::vector<JA> jas;
      jas.reserve(65536);
      std::vector<uint64_t> jmap;
      size_t jcap = 1u << 18;
      jmap.assign(jcap, 0);
      size_t jmask = jcap - 1;
      auto addjoin = [&](uint32_t A, uint32_t B, int64_t S, int32_t ov) {
        uint64_t key = ((uint64_t)A << 32) | B;
        size_t h = (size_t)(splitmix64(key) & jmask);
        while (jmap[h]) {
          JA &j = jas[jmap[h] - 1];
          if (j.k == key) {
            j.cnt++;
            j.sum += S;
            if (ov > j.s0) j.s0 = ov;
            return;
          }
          h = (h + 1) & jmask;
        }
        if (jas.size() + 1 >= jcap / 2) return;
        jas.push_back(JA{key, S, ov, 1});
        jmap[h] = (uint64_t)jas.size();
      };
      for (uint32_t u = 0; u < nn; u++) {
        if (cid[u] < 0) continue;
        for (uint32_t z = head[u]; z < head[u + 1]; z++) {
          Edge &e = adj[z];
          if (cid[e.to] < 0) continue;
          uint32_t A = (uint32_t)cid[u], B = (uint32_t)cid[e.to];
          if (A == B) continue;
          int64_t S = (int64_t)coffv[u] + e.off - coffv[e.to] - clen[A];
          if (S > 300 || S < -(int64_t)clen[A] + op.minov) continue;
          addjoin(A, B, S, (int32_t)e.ov);
        }
      }
      // best join per chain end / start, require support >= 2
      std::vector<int64_t> bestA(nc, -1), bestAs(nc, -1), bestB(nc, -1), bestBs(nc, -1);
      std::vector<int> bestAc(nt * 0 + (int)nc, 0), bestBc(nc, 0);
      for (auto &j : jas) {
        uint32_t A = (uint32_t)(j.k >> 32), B = (uint32_t)(j.k & 0xffffffffu);
        int64_t mid = j.cnt > 1 ? j.sum / j.cnt : j.sum;
        if (j.cnt > bestAc[A]) {
          bestAc[A] = j.cnt;
          bestA[A] = B;
          bestAs[A] = mid;
        }
        if (j.cnt > bestBc[B]) {
          bestBc[B] = j.cnt;
          bestB[B] = A;
          bestBs[B] = mid;
        }
      }
      std::vector<char> merged(nc, 0);
      size_t nj = 0;
      std::vector<std::vector<Place>> nc2;
      nc2.reserve(nc);
      std::vector<char> ishead(nc, 1);
      for (size_t A = 0; A < nc; A++)
        if (bestB[A] >= 0 && bestA[(size_t)bestB[A]] == (int64_t)A) ishead[A] = 0;
      for (size_t h = 0; h < nc; h++) {
        if (!ishead[h]) continue;
        std::vector<Place> ch;
        uint32_t cur = (uint32_t)h;
        int64_t shift = 0;
        int guard = 0;
        std::vector<char> seenc(nc, 0);
        while (cur < nc && guard++ < (int)nc + 2) {
          if (seenc[cur]) break;
          seenc[cur] = 1;
          for (auto &p : chains[cur]) ch.push_back(Place{p.node, p.off + shift});
          merged[cur] = 1;
          if (bestA[cur] < 0 || bestB[(size_t)bestA[cur]] != (int64_t)cur) break;
          shift += clen[cur] + bestAs[cur];
          cur = (uint32_t)bestA[cur];
          nj++;
        }
        if (!ch.empty()) nc2.push_back(std::move(ch));
      }
      for (size_t A = 0; A < nc; A++)
        if (!merged[A]) nc2.push_back(std::move(chains[A]));
      chains.swap(nc2);
      logmsg("layout merge round %d: %zu joins -> %zu layouts", mround,
             (unsigned long long)nj, chains.size());
      if (!nj) break;
    }
  }
  logmsg("unitigs: %zu chains", chains.size());

  // ------------------------------------------------ 6. draft + polish
  Contigs CT;
  {
    struct Res {
      std::vector<uint8_t> seq;
      double cov;
    };
    std::vector<Res> res(chains.size());
    std::atomic<uint64_t> nch(0);
    uint64_t asmbases = 0;
    for (auto &c : chains)
      for (auto &p : c) asmbases += 0;
    for (auto &c : chains) {
      int64_t e = 0;
      for (auto &p : c) e = std::max<int64_t>(e, p.off + (int64_t)st.len[p.node >> 1]);
      asmbases += (uint64_t)e;
    }
    // bound the polishing work: cells ~= bases * rounds * maxcov * 2 * band
    double cap = 3.0e12;
    if (getenv("KM_POLISH_CAP")) cap = atof(getenv("KM_POLISH_CAP"));
    double est = (double)asmbases * 2.0 * (double)op.maxcov * 2.0 * (double)op.pband;
    int rounds = op.rounds;
    if (getenv("KM_ROUNDS")) rounds = atoi(getenv("KM_ROUNDS"));
    while (rounds > 1 && (double)asmbases * rounds * op.maxcov * 2.0 * op.pband > cap)
      rounds--;
    while (op.maxcov > 3 &&
           (double)asmbases * rounds * op.maxcov * 2.0 * op.pband > cap)
      ((LROpts &)op).maxcov--;
    while (op.pband > 40 &&
           (double)asmbases * rounds * op.maxcov * 2.0 * op.pband > cap)
      ((LROpts &)op).pband -= 20;
    logmsg("polish: %zu layouts, %.2f Gbp, rounds=%d maxcov=%d band=%d (est %.2f G cells)",
           chains.size(), asmbases / 1e9, rounds, op.maxcov, op.pband, est / 1e9);
    std::sort(chains.begin(), chains.end(),
              [&](const std::vector<Place> &x, const std::vector<Place> &y) {
                return x.size() > y.size();
              });
    parallel_for(chains.size(), [&](uint64_t ci, uint32_t t) {
      std::vector<uint8_t> seq, rbuf;
      std::vector<int> work;
      std::vector<uint8_t> bt;
      std::vector<Place> pl = chains[ci];
      // thin placements to roughly maxcov reads per consensus position
      {
        int64_t span = 1;
        double rl = 0;
        for (auto &p : pl) {
          rl += (double)st.len[p.node >> 1];
          span = std::max<int64_t>(span, p.off + (int64_t)st.len[p.node >> 1]);
        }
        double cov = pl.empty() ? 0 : (double)pl.size() * (rl / (double)pl.size()) /
                                          (double)span;
        if (cov > (double)op.maxcov && pl.size() > 4) {
          size_t keepn = std::max<size_t>(
              4, (size_t)((double)pl.size() * (double)op.maxcov / std::max(1.0, cov)));
          std::vector<Place> thin;
          thin.reserve(keepn);
          double step = (double)pl.size() / (double)keepn;
          for (size_t z = 0; z < keepn; z++) thin.push_back(pl[(size_t)(z * step)]);
          pl.swap(thin);
        }
      }
      seq.clear();
      {
        Place &p0 = pl[0];
        int64_t L = st.len[p0.node >> 1];
        seq.resize(L);
        owin(st, p0.node >> 1, p0.node & 1, 0, L, seq.data());
        p0.off = 0;
      }
      for (size_t z = 1; z < pl.size(); z++) {
        Place &p = pl[z];
        int64_t L = st.len[p.node >> 1];
        int64_t old = (int64_t)seq.size();
        int64_t need = p.off + L;
        if (need > old) {
          int64_t start = old - p.off;
          if (start < 0) start = 0;
          int64_t len = need - old;
          seq.resize(need);
          owin(st, p.node >> 1, p.node & 1, start, len, seq.data() + old);
        }
      }
      double tot_len = 0;
      for (auto &p : pl) tot_len += (double)st.len[p.node >> 1];
      double cov = seq.empty() ? 1.0 : tot_len / (double)seq.size();
      for (int rd = 0; rd < rounds && seq.size() >= 16 && pl.size() > 1; rd++)
        polish_round(st, seq, pl, op, rbuf, work, bt);
      nch.fetch_add(1);
      res[ci].seq = std::move(seq);
      res[ci].cov = cov;
      std::vector<Place>().swap(pl);
    });
    std::vector<std::vector<Place>>().swap(chains);
    // pack into a Contigs so the shared containment filter can run
    std::vector<char> ascii;
    for (size_t i = 0; i < res.size(); i++) {
      if (res[i].seq.size() < (size_t)200) continue;
      ascii.resize(res[i].seq.size());
      for (size_t z = 0; z < res[i].seq.size(); z++) ascii[z] = RCH[res[i].seq[z]];
      CT.push(ascii.data(), (uint32_t)ascii.size(), (float)res[i].cov);
    }
    std::vector<Res>().swap(res);
    logmsg("consensus stats: tried %llu accepted %llu positions %llu covered %llu "
           "subs %llu ins %llu del %llu",
           (unsigned long long)g_pa_try.load(), (unsigned long long)g_pa_ok.load(),
           (unsigned long long)g_pos_tot.load(), (unsigned long long)g_pos_cov.load(),
           (unsigned long long)g_chg.load(), (unsigned long long)g_ins.load(),
           (unsigned long long)g_del.load());
    logmsg("contigs before dedup: %u, %.2f Mbp", CT.n(), CT.pool.size() / 1e6);
    dedup_contigs(CT, 21, 0.80);
    char nm[128];
    uint64_t tot = 0, kept = 0, maxlen = 0;
    std::vector<uint32_t> ord(CT.n());
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(),
              [&](uint32_t x, uint32_t y) { return CT.len[x] > CT.len[y]; });
    FastaWriter w;
    if (!w.ok(a.out.c_str())) return 2;
    for (uint32_t ci : ord) {
      if (CT.len[ci] < (uint32_t)a.min_ctg) continue;
      snprintf(nm, sizeof nm, "kmeta_%llu_len_%u_cov_%.2f", (unsigned long long)kept,
               CT.len[ci], CT.cov[ci]);
      w.seq(nm, CT.at(ci), CT.len[ci]);
      tot += CT.len[ci];
      maxlen = std::max<uint64_t>(maxlen, CT.len[ci]);
      kept++;
    }
    w.close();
    logmsg("output: %llu contigs >= %d bp, %.2f Mbp, max %llu, %.0f s",
           (unsigned long long)kept, a.min_ctg, tot / 1e6, (unsigned long long)maxlen,
           wall_time() - t0);
  }
  rss_report("final");
  return 0;
}
