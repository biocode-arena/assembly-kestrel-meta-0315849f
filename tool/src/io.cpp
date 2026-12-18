// Kestrel-Meta: sequence file io helpers.
#include <cstring>

#include "gz.h"
#include "pipeline.h"

bool FastaWriter::ok(const char *path) {
  f = fopen(path, "w");
  return f != nullptr;
}
void FastaWriter::seq(const char *name, const char *s, size_t n) {
  fprintf(f, ">%s\n", name);
  size_t p = 0;
  while (p < n) {
    size_t c = n - p < 60 ? n - p : 60;
    fwrite(s + p, 1, c, f);
    fputc('\n', f);
    p += c;
  }
}
void FastaWriter::close() {
  if (f) fclose(f);
  f = nullptr;
}

bool read_fasta(const char *path, std::vector<FastaRec> &recs) {
  FILE *f = fopen(path, "r");
  if (!f) return false;
  std::vector<char> line;
  line.resize(1 << 20);
  FastaRec cur;
  bool have = false;
  while (fgets(line.data(), (int)line.size(), f)) {
    std::string s(line.data());
    while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
    if (!s.empty() && s[0] == '>') {
      if (have) recs.push_back(std::move(cur));
      cur = FastaRec();
      cur.name = s.substr(1);
      have = true;
    } else if (have) {
      cur.s.insert(cur.s.end(), s.begin(), s.end());
    }
  }
  if (have) recs.push_back(std::move(cur));
  fclose(f);
  return true;
}

int probe_read_len(const std::string &path) {
  GzReader g;
  if (!g.open(path.c_str())) return -1;
  std::vector<char> buf(1 << 18);
  int64_t n = g.fill(buf.data(), (int64_t)buf.size());
  int res = -1;
  if (n > 8) {
    size_t p = 0;
    while (p < (size_t)n && buf[p] != '\n') p++;
    if (p + 1 < (size_t)n) {
      size_t s0 = p + 1;
      while (p < (size_t)n && buf[p] != '\n') p++;
      if (p > s0) res = (int)(p - s0);
    }
  }
  g.close();
  if (res > 500) res = -1;  // long reads: caller decides
  return res;
}
