// Kestrel-Meta: DEFLATE / gzip decompressor (own implementation).
#include "gz.h"

#include <algorithm>
#include <cstring>

namespace {

static const uint16_t LBASE[29] = {3,  4,  5,  6,  7,  8,  9,  10,  11,  13,
                                   15, 17, 19, 23, 27, 31, 35, 43, 51, 59,
                                   67, 83, 99, 115, 131, 163, 195, 227, 258};
static const uint8_t LEXT[29] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,
                                 4,4,4,4,5,5,5,5,0};
static const uint16_t DBASE[30] = {1,    2,    3,    4,    5,    7,    9,
                                   13,   17,   25,   33,   49,   65,   97,
                                   129,  193,  257,  385,  513,  769,  1025,
                                   1537, 2049, 3073, 4097, 6145, 8193, 12289,
                                   16385, 24577};
static const uint8_t DEXT[30] = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,
                                 7,7,8,8,9,9,10,10,11,11,12,12,13,13};
static const uint8_t CORDER[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,
                                   3,13,2,14,1,15};

static inline uint32_t revbits(uint32_t v, int n) {
  static uint8_t R[256];
  static bool init = false;
  if (!init) {
    for (int i = 0; i < 256; i++) {
      int r = 0;
      for (int b = 0; b < 8; b++) r |= (((i >> b) & 1) << (7 - b));
      R[i] = (uint8_t)r;
    }
    init = true;
  }
  v = ((R[v & 255]) << 24) | (R[(v >> 8) & 255] << 16) | (R[(v >> 16) & 255] << 8) |
      R[(v >> 24) & 255];
  return v >> (32 - n);
}

static HuffT *build_huff(const uint8_t *len, int n, int fastbits) {
  HuffT *h = new HuffT();
  h->fastbits = fastbits;
  h->mask = (1u << fastbits) - 1;
  for (int i = 0; i < n; i++) h->counts[len[i]]++;
  h->counts[0] = 0;
  int total = 0, code = 0;
  for (int l = 1; l <= 15; l++) {
    h->base[l] = total;
    total += h->counts[l];
    h->first[l] = code;
    code = (code + h->counts[l]) << 1;
  }
  if (total > (1 << fastbits) && fastbits > 1) {
    // nothing to do: longer codes fall back to the slow path
  }
  h->sym.resize(total ? total : 1);
  int nextc[16];
  for (int l = 0; l < 16; l++) nextc[l] = h->first[l];
  h->fast.assign((size_t)1 << fastbits, -1);
  for (int i = 0; i < n; i++) {
    int l = len[i];
    if (!l) continue;
    int cv = nextc[l]++;
    h->sym[h->base[l] + (cv - h->first[l])] = (uint16_t)i;
    if (l <= fastbits) {
      uint32_t idx = revbits((uint32_t)cv, l);
      int rep = 1 << (fastbits - l);
      int32_t ent = (int32_t)(((uint32_t)i << 4) | (uint32_t)l);
      for (int r = 0; r < rep; r++) h->fast[idx | ((uint32_t)r << l)] = ent;
    }
  }
  return h;
}

static inline int decode_sym(const HuffT *h, uint32_t peek, uint32_t &nb) {
  int32_t e = h->fast[peek & h->mask];
  if (e >= 0) {
    nb = (uint32_t)(e & 15);
    return e >> 4;
  }
  int L = h->fastbits;
  uint32_t cv = revbits(peek & h->mask, L);
  for (int l = L + 1; l <= 15; l++) {
    cv = (cv << 1) | ((peek >> (l - 1)) & 1u);
    int idx = (int)cv - h->first[l];
    if (idx >= 0 && idx < h->counts[l]) {
      nb = (uint32_t)l;
      return h->sym[h->base[l] + idx];
    }
  }
  return -1;
}

}  // namespace

bool GzReader::open(const char *path) {
  in_ = fopen(path, "rb");
  if (!in_) {
    fprintf(stderr, "kestrel: cannot open %s\n", path);
    return false;
  }
  ibuf_.resize(1 << 20);
  ipos_ = ilen_ = 0;
  hist_.assign(32768, 0);
  state_ = 0;
  return true;
}

void GzReader::free_tables() {
  delete lit_;
  delete dst_;
  lit_ = dst_ = nullptr;
  dyn_ = false;
}

void GzReader::close() {
  free_tables();
  if (in_) fclose(in_);
  in_ = nullptr;
}

int GzReader::get_input_byte() {
  if (bitcnt_ >= 8) {
    int v = (int)(bitbuf_ & 0xFF);
    bitbuf_ >>= 8;
    bitcnt_ -= 8;
    return v;
  }
  if (ipos_ == ilen_) {
    ilen_ = fread(ibuf_.data(), 1, ibuf_.size(), in_);
    ipos_ = 0;
    if (!ilen_) return -1;
  }
  return ibuf_[ipos_++];
}

bool GzReader::refill_bits() {
  while (bitcnt_ <= 56) {
    if (ipos_ == ilen_) {
      ilen_ = fread(ibuf_.data(), 1, ibuf_.size(), in_);
      ipos_ = 0;
      if (!ilen_) return false;
    }
    size_t avail = ilen_ - ipos_;
    while (avail && bitcnt_ <= 56) {
      bitbuf_ |= (uint64_t)ibuf_[ipos_] << bitcnt_;
      ipos_++;
      avail--;
      bitcnt_ += 8;
    }
  }
  return true;
}

void GzReader::align_bits() {
  int d = bitcnt_ & 7;
  drop(d);
}

// 0 ok, 1 clean end of stream, -1 error
int GzReader::read_member_header() {
  // ensure no stale bits
  if (bitcnt_ & 7) { failed = true; return -1; }
  int c0 = get_input_byte();
  if (c0 < 0) return 1;
  int c1 = get_input_byte();
  if (c1 < 0) { failed = true; return -1; }
  if (c0 != 0x1f || c1 != 0x8b) {
    if (members_ > 0) return 1;  // trailing CRC/ISIZE of the finished member
    if (c0 == '@') {  // uncompressed FASTQ: read as plain text
      plain_ = true;
      // push the two bytes back into the bit buffer (bitcnt_==0 here)
      bitbuf_ = (uint64_t)c0 | ((uint64_t)c1 << 8);
      bitcnt_ = 16;
      return 0;
    }
    failed = true;
    return -1;
  }
  int cm = get_input_byte();
  if (cm != 8) { failed = true; return -1; }
  int flg = get_input_byte();
  for (int i = 0; i < 6; i++) get_input_byte();  // MTIME,XFL,OS
  if (flg & 4) {  // FEXTRA
    int l = get_input_byte(), h = get_input_byte();
    int n = l | (h << 8);
    while (n-- > 0) get_input_byte();
  }
  if (flg & 8)
    while (get_input_byte() > 0) {
    }
  if (flg & 16)
    while (get_input_byte() > 0) {
    }
  if (flg & 2) get_input_byte(), get_input_byte();
  bitbuf_ = 0;
  bitcnt_ = 0;
  members_++;
  return 0;
}

// 0 ok, 1 clean end, -1 error
int GzReader::start_block() {
  if (bitcnt_ < 3 && !refill_bits()) { failed = true; return -1; }
  uint32_t bfinal = peek(1);
  uint32_t btype = peek(3) >> 1;
  drop(3);
  last_block_ = bfinal != 0;
  stored_ = false;
  if (btype == 0) {
    align_bits();
    int l0 = get_input_byte(), l1 = get_input_byte();
    int n0 = get_input_byte(), n1 = get_input_byte();
    if (l0 < 0 || l1 < 0 || n0 < 0 || n1 < 0) { failed = true; return -1; }
    stored_left_ = (uint64_t)((l0 | (l1 << 8)));
    stored_ = true;
    free_tables();
    return 0;
  }
  if (btype == 1) {
    if (!lit_ || !dyn_) {
      free_tables();
      uint8_t lens[288], ld[32];
      for (int i = 0; i < 144; i++) lens[i] = 8;
      for (int i = 144; i < 256; i++) lens[i] = 9;
      for (int i = 256; i < 280; i++) lens[i] = 7;
      for (int i = 280; i < 288; i++) lens[i] = 8;
      for (int i = 0; i < 32; i++) ld[i] = 5;
      lit_ = build_huff(lens, 288, 10);
      dst_ = build_huff(ld, 32, 6);
      dyn_ = false;
    }
    return 0;
  }
  if (btype != 2) { failed = true; return -1; }
  if (bitcnt_ < 20 && !refill_bits()) { failed = true; return -1; }
  int hlit = peek(5) + 257;
  drop(5);
  int hdist = peek(5) + 1;
  drop(5);
  int hclen = peek(4) + 4;
  drop(4);
  uint8_t clen[19] = {0};
  for (int i = 0; i < hclen; i++) {
    while (bitcnt_ < 8 && !refill_bits()) { failed = true; return -1; }
    clen[CORDER[i]] = (uint8_t)peek(3);
    drop(3);
  }
  HuffT *cc = build_huff(clen, 19, 7);
  uint8_t lens[288 + 32];
  int i = 0;
  while (i < hlit + hdist) {
    while (bitcnt_ < 48 && !refill_bits()) { failed = true; return -1; }
    uint32_t nb;
    int sym = decode_sym(cc, peek(16), nb);
    if (sym < 0) { delete cc; failed = true; return -1; }
    drop(nb);
    if (sym < 16) {
      lens[i++] = (uint8_t)sym;
    } else if (sym == 16) {
      if (bitcnt_ < 8 && !refill_bits()) { delete cc; failed = true; return -1; }
      int rep = 3 + (int)peek(2);
      drop(2);
      if (i == 0) { delete cc; failed = true; return -1; }
      uint8_t v = lens[i - 1];
      while (rep-- && i < hlit + hdist) lens[i++] = v;
    } else if (sym == 17) {
      if (bitcnt_ < 8 && !refill_bits()) { delete cc; failed = true; return -1; }
      int rep = 3 + (int)peek(3);
      drop(3);
      while (rep-- && i < hlit + hdist) lens[i++] = 0;
    } else {
      if (bitcnt_ < 8 && !refill_bits()) { delete cc; failed = true; return -1; }
      int rep = 11 + (int)peek(7);
      drop(7);
      while (rep-- && i < hlit + hdist) lens[i++] = 0;
    }
  }
  delete cc;
  if (i > hlit + hdist) { failed = true; return -1; }
  free_tables();
  lit_ = build_huff(lens, hlit, 11);
  dst_ = build_huff(lens + hlit, hdist, 10);
  dyn_ = true;
  return 0;
}

int64_t GzReader::plain_copy(char *out, int64_t outcap, int64_t o) {
  while (o < outcap) {
    if (bitcnt_ >= 8) {
      out[o++] = (char)(bitbuf_ & 0xFF);
      bitbuf_ >>= 8;
      bitcnt_ -= 8;
      continue;
    }
    if (ipos_ == ilen_) {
      ilen_ = fread(ibuf_.data(), 1, ibuf_.size(), in_);
      ipos_ = 0;
      if (!ilen_) { state_ = 3; break; }
    }
    size_t n = std::min<int64_t>(outcap - o, (int64_t)(ilen_ - ipos_));
    memcpy(out + o, ibuf_.data() + ipos_, n);
    o += (int64_t)n;
    ipos_ += n;
  }
  return o;
}

int64_t GzReader::fill(char *out, int64_t outcap) {
  if (failed || outcap < 1024) return -1;
  int64_t o = 0;
  const uint64_t hbase = hpos_;
  if (plain_) return plain_copy(out, outcap, 0);
  for (;;) {
    if (state_ == 3) break;
    if (state_ == 0) {
      int r = read_member_header();
      if (r != 0) {
        if (r < 0) failed = true;
        else state_ = 3;
        break;
      }
      if (plain_) {
        o = plain_copy(out, outcap, o);
        break;
      }
      state_ = 2;
    }
    if (state_ == 2) {
      int r = start_block();
      if (r != 0) {
        if (r < 0) failed = true;
        break;
      }
      state_ = 1;
    }
    if (stored_) {
      while (stored_left_ && o + 300 < outcap) {
        if (bitcnt_ == 0 && ipos_ < ilen_) {
          size_t n = std::min<size_t>(stored_left_, ilen_ - ipos_);
          if ((int64_t)n > outcap - o) n = (size_t)(outcap - o);
          memcpy(out + o, ibuf_.data() + ipos_, n);
          ipos_ += n;
          o += (int64_t)n;
          stored_left_ -= n;
        } else {
          int c = get_input_byte();
          if (c < 0) { failed = true; break; }
          out[o++] = (char)c;
          stored_left_--;
        }
      }
      if (!stored_left_) state_ = 2;
      if (o + 300 >= outcap) break;
      continue;
    }
    // compressed block
    for (;;) {
      if (o + 300 > outcap) break;
      if (bitcnt_ < 48 && !refill_bits()) { failed = true; break; }
      uint32_t nb;
      int sym = decode_sym(lit_, (uint32_t)bitbuf_, nb);
      if (sym < 0) { failed = true; break; }
      drop(nb);
      if (sym < 256) {
        out[o++] = (char)sym;
        continue;
      }
      if (sym == 256) {
        if (last_block_) {
          align_bits();
          state_ = 0;  // maybe another member
        } else {
          state_ = 2;
        }
        break;
      }
      int li = sym - 257;
      if (li < 0 || li >= 29) { failed = true; break; }
      if (bitcnt_ < 32 && !refill_bits()) { failed = true; break; }
      uint32_t mlen = (uint32_t)LBASE[li] + peek(LEXT[li]);
      drop(LEXT[li]);
      if (bitcnt_ < 48 && !refill_bits()) { failed = true; break; }
      int ds = decode_sym(dst_, (uint32_t)bitbuf_, nb);
      if (ds < 0 || ds >= 30) { failed = true; break; }
      drop(nb);
      if (bitcnt_ < 32 && !refill_bits()) { failed = true; break; }
      uint32_t d = (uint32_t)DBASE[ds] + peek(DEXT[ds]);
      drop(DEXT[ds]);
      if (d == 0 || (size_t)d > (size_t)o + 32768) { failed = true; break; }
      // copy mlen bytes from distance d back of (out+o)
      while (mlen && o < (int64_t)d) {
        out[o] = hist_[(hbase + (uint64_t)o - d) & 32767];
        o++;
        mlen--;
      }
      if (mlen) {
        if (mlen >= 16 && d >= 16) {
          while (mlen) {
            size_t cp = std::min<uint32_t>(d, mlen);
            memcpy(out + o, out + o - d, cp);
            o += cp;
            mlen -= (uint32_t)cp;
          }
        } else {
          char *p = out + o;
          const char *q = p - d;
          for (uint32_t i = 0; i < mlen; i++) p[i] = q[i];
          o += mlen;
          mlen = 0;
        }
      }
    }
    if (o + 300 > outcap) break;
    if (failed) break;
  }
  // refresh history ring
  if (o > 0) {
    uint64_t n = std::min<uint64_t>((uint64_t)o, 32768);
    for (uint64_t i = 0; i < n; i++)
      hist_[(hbase + (uint64_t)o - n + i) & 32767] = out[o - (int64_t)n + (int64_t)i];
    hpos_ += (uint64_t)o;
  }
  if (failed) return -1;
  return o;
}
