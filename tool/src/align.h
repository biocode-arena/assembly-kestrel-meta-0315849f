// Kestrel-Meta: banded affine-gap aligner (query vs target, 2-bit base codes).
// Used for overlap verification and read-to-consensus alignment.
#ifndef KM_ALIGN_H
#define KM_ALIGN_H

#include <cstdint>
#include <vector>

struct AlnOp {
  uint8_t op;  // 0 = match/mismatch(M), 1 = insertion to target (I), 2 = deletion (D)
  uint32_t len;
};

struct Aln {
  std::vector<AlnOp> cig;
  int64_t score = 0;
  uint32_t matches = 0;   // identical bases
  uint32_t alen = 0;      // aligned target bases
  uint32_t qlen = 0;
  int32_t qstart = 0, qend = 0;
  int32_t tstart = 0, tend = 0;
  bool ok = false;
};

// q[0..ql) vs t[0..tl): global alignment restricted to |j - (i + diag0)| <= W.
// Scoring: match +mat, mismatch -mis, gap open + (gapo + gape*k) with gapo<0.
bool band_align(const uint8_t *q, int ql, const uint8_t *t, int tl, int32_t diag0, int W,
                int mat, int mis, int gapo, int gape, Aln &out, std::vector<int> &work,
                std::vector<uint8_t> &bt);

// number of matching bases along a fixed diagonal (no indels), used as a cheap
// pre-filter before the DP.
int diag_matches(const uint8_t *q, int ql, const uint8_t *t, int tl, int32_t diag, int n);

#endif
