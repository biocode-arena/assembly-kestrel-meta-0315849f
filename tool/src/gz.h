// Kestrel-Meta: self-contained gzip (DEFLATE) decompressor.
// No external compression library is used or linked.
#ifndef KM_GZ_H
#define KM_GZ_H

#include <cstdint>
#include <cstdio>
#include <vector>

struct HuffT {
  int32_t counts[17] = {0};
  int32_t first[17] = {0};
  int32_t base[17] = {0};
  std::vector<uint16_t> sym;
  int fastbits = 0;
  uint32_t mask = 0;
  std::vector<int32_t> fast;  // (sym<<4)|len, or -1 for longer codes
};

class GzReader {
 public:
  GzReader() {}
  ~GzReader() { close(); }
  bool open(const char *path);
  void close();
  int64_t fill(char *out, int64_t outcap);  // >=0 bytes, -1 hard error
  bool eof() const { return state_ == 3; }
  bool failed = false;

 private:
  int get_input_byte();
  int64_t plain_copy(char *out, int64_t outcap, int64_t o);
  void align_bits();
  bool refill_bits();
  int read_member_header();  // 0 ok, 1 eof(clean), -1 error
  int start_block();         // 0 ok, 1 eof(clean), -1 error
  uint32_t peek(int n) const { return (uint32_t)(bitbuf_ & ((1ULL << n) - 1)); }
  void drop(int n) { bitbuf_ >>= n; bitcnt_ -= n; }
  void free_tables();

  FILE *in_ = nullptr;
  std::vector<uint8_t> ibuf_;
  size_t ipos_ = 0, ilen_ = 0;
  uint64_t bitbuf_ = 0;
  int bitcnt_ = 0;
  int state_ = 0;  // 0 header, 2 block head, 1 in block, 3 done
  int members_ = 0;
  bool plain_ = false;
  bool last_block_ = false;
  bool stored_ = false;
  uint64_t stored_left_ = 0;
  HuffT *lit_ = nullptr, *dst_ = nullptr;
  bool dyn_ = false;
  std::vector<char> hist_;  // 32 KiB sliding history ring
  uint64_t hpos_ = 0;
};

#endif
