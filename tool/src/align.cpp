// Kestrel-Meta: banded affine-gap aligner implementation.
#include "align.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "common.h"

static const int NEG = -100000000;

int diag_matches(const uint8_t *q, int ql, const uint8_t *t, int tl, int32_t diag, int n) {
  int i0 = std::max<int32_t>(0, -diag);
  int j0 = i0 + diag;
  int lim = std::min(ql - i0, tl - j0);
  if (lim <= 0) return 0;
  if (n > lim) n = lim;
  int step = lim / n;
  if (step < 1) step = 1;
  int hit = 0, tot = 0;
  for (int s = 0; s < lim; s += step) {
    tot++;
    if (q[i0 + s] == t[j0 + s]) hit++;
  }
  return tot ? (1000 * hit) / tot : 0;
}

bool band_align(const uint8_t *q, int ql, const uint8_t *t, int tl, int32_t diag0, int W,
                int mat, int mis, int gapo, int gape, Aln &out, std::vector<int> &work,
                std::vector<uint8_t> &bt) {
  out.cig.clear();
  out.ok = false;
  out.matches = out.alen = out.qlen = 0;
  if (ql <= 0 || tl <= 0) return false;
  int D = diag0 - W;
  int BW = 2 * W + 1;
  // band must be able to contain the endpoint
  int kend = tl - (ql + D);
  if (kend < 0 || kend >= BW) return false;
  size_t need = (size_t)(ql + 2) * BW;
  if (bt.size() < need) bt.resize(need);
  (void)work;
  // Two score rows plus one traceback byte per cell.
  std::vector<int> Mp(BW, NEG), Xp(BW, NEG), Yp(BW, NEG), Mc(BW), Xc(BW), Yc(BW);
  for (int i = 0; i <= ql; i++) {
    int lo = i + D;  // j at k=0
    for (int k = 0; k < BW; k++) {
      int j = lo + k;
      if (j < 0 || j > tl) {
        Mc[k] = Xc[k] = Yc[k] = NEG;
        bt[(size_t)i * BW + k] = 0;
        continue;
      }
      uint8_t code = 0;
      int mv = NEG, xv = NEG, yv = NEG;
      if (i == 0 && j == 0) {
        mv = 0;
      } else {
        if (i > 0 && j > 0) {
          int kp = k;  // (i-1, j-1) sits at the same index in the previous row
          if (kp >= 0 && kp < BW) {
            int best = Mp[kp], from = 0;
            if (Xp[kp] > best) {
              best = Xp[kp];
              from = 1;
            }
            if (Yp[kp] > best) {
              best = Yp[kp];
              from = 2;
            }
            if (best > NEG / 2) {
              int s = (q[i - 1] == t[j - 1]) ? mat : -mis;
              mv = best + s;
              code = (uint8_t)from;
            }
          }
        }
        if (i > 0) {
          int kp = k + 1;  // (i-1, j) in previous row
          if (kp >= 0 && kp < BW) {
            int a = Mp[kp] > NEG / 2 ? Mp[kp] + gapo + gape : NEG;
            int b = Xp[kp] > NEG / 2 ? Xp[kp] + gape : NEG;
            if (b > a) {
              xv = b;
              code |= 4;  // X came from X
            } else
              xv = a;
          }
        }
        if (j > 0 && k > 0) {
          int a = Mc[k - 1] > NEG / 2 ? Mc[k - 1] + gapo + gape : NEG;
          int b = Yc[k - 1] > NEG / 2 ? Yc[k - 1] + gape : NEG;
          if (b > a) {
            yv = b;
            code |= 8;  // Y came from Y
          } else
            yv = a;
        }
      }
      Mc[k] = mv;
      Xc[k] = xv;
      Yc[k] = yv;
      bt[(size_t)i * BW + k] = code;
    }
    if (i < ql) {
      Mp.swap(Mc);
      Xp.swap(Xc);
      Yp.swap(Yc);
    }
  }
  // traceback
  int i = ql, j = tl, k = kend;
  int state = 0;
  {
    int best = Mc[k];
    state = 0;
    if (Xc[k] > best) {
      best = Xc[k];
      state = 1;
    }
    if (Yc[k] > best) {
      best = Yc[k];
      state = 2;
    }
    if (best <= NEG / 2) return false;
    out.score = best;
  }
  std::vector<uint8_t> ops;
  ops.reserve((size_t)ql + tl + 4);
  while (i > 0 || j > 0) {
    if (k < 0 || k >= BW) return false;
    uint8_t code = bt[(size_t)i * BW + k];
    if (state == 0) {
      if (i == 0 || j == 0) return false;
      ops.push_back(0);
      int from = code & 3;
      i--;
      j--;
      k = (j) - (i + D);
      state = from;
      if (state == 0) continue;
      // continue in the chosen matrix at the new cell
      continue;
    } else if (state == 1) {
      // insertion in query (extra query base)
      if (i == 0) return false;
      ops.push_back(1);
      bool fromX = (code & 4) != 0;
      i--;
      k++;
      state = fromX ? 1 : 0;
      continue;
    } else {
      if (j == 0) return false;
      ops.push_back(2);
      bool fromY = (code & 8) != 0;
      j--;
      k--;
      state = fromY ? 2 : 0;
      continue;
    }
  }
  std::reverse(ops.begin(), ops.end());
  // build cigar
  {
    char last = 255;
    uint32_t run = 0;
    for (size_t z = 0; z < ops.size(); z++) {
      if (ops[z] == last) run++;
      else {
        if (run) out.cig.push_back(AlnOp{(uint8_t)last, run});
        last = ops[z];
        run = 1;
      }
    }
    if (run) out.cig.push_back(AlnOp{(uint8_t)last, run});
  }
  uint32_t qi = 0, tj = 0, mm = 0, al = 0;
  for (auto &o : out.cig) {
    if (o.op == 0) {
      for (uint32_t z = 0; z < o.len; z++) {
        if (q[qi + z] == t[tj + z]) mm++;
      }
      qi += o.len;
      tj += o.len;
      al += o.len;
    } else if (o.op == 1)
      qi += o.len;
    else {
      tj += o.len;
      al += o.len;
    }
  }
  out.matches = mm;
  out.alen = al;
  out.qlen = qi;
  out.tstart = 0;
  out.tend = (int)tj;
  out.ok = true;
  return true;
}
