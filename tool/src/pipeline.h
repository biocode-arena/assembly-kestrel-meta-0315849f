// Kestrel-Meta: shared pipeline declarations.
#ifndef KM_PIPELINE_H
#define KM_PIPELINE_H

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

struct Args {
  std::string tech;  // illumina | ont | hifi
  std::vector<std::string> files;
  std::string out;
  int threads = 8;
  int k = 0;        // 0 = auto
  int trim_q = 0;   // Mott quality threshold (0 = off)
  int cutoff = 0;   // k-mer count cutoff (0 = auto)
  int min_ctg = 500;
  bool scaffold = true;
  int stride = 1;  // k-mer index stride for read mapping
};

struct Contigs {
  std::vector<char> pool;
  std::vector<uint32_t> off, len;
  std::vector<float> cov;
  uint32_t n() const { return (uint32_t)len.size(); }
  const char *at(uint32_t i) const { return pool.data() + off[i]; }
  void push(const char *s, uint32_t n_, float c);
  void clear() {
    pool.clear();
    off.clear();
    len.clear();
    cov.clear();
  }
};

void dedup_contigs(Contigs &C, uint32_t k, double frac_thr);
int asm_short(const Args &a);
int asm_long(const Args &a);
int scaffolding(const Args &a, Contigs &in, Contigs &out);

struct FastaWriter {
  FILE *f = nullptr;
  bool ok(const char *path);
  void seq(const char *name, const char *s, size_t n);
  void close();
};

struct FastaRec {
  std::string name;
  std::vector<char> s;
};
bool read_fasta(const char *path, std::vector<FastaRec> &recs);
int probe_read_len(const std::string &path);

#endif
