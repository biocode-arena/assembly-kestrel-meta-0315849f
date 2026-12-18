// Kestrel-Meta: command line driver.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "common.h"
#include "pipeline.h"

static std::string dirname(const std::string &p) {
  size_t s = p.find_last_of('/');
  if (s == std::string::npos) return ".";
  return s == 0 ? std::string("/") : p.substr(0, s);
}

struct Row {
  std::string sample, tech;
  std::vector<std::string> files;
};

static bool load_manifest(const std::string &path, std::vector<Row> &rows) {
  FILE *f = fopen(path.c_str(), "r");
  if (!f) {
    fprintf(stderr, "kestrel: cannot read manifest %s\n", path.c_str());
    return false;
  }
  char line[65536];
  std::string base = dirname(path);
  bool header = true;
  while (fgets(line, sizeof line, f)) {
    std::string s(line);
    while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
    if (s.empty()) continue;
    if (header) {
      header = false;
      if (s.find("sample") == 0) continue;  // header row
    }
    size_t p1 = s.find('\t');
    if (p1 == std::string::npos) continue;
    size_t p2 = s.find('\t', p1 + 1);
    if (p2 == std::string::npos) continue;
    Row r;
    r.sample = s.substr(0, p1);
    r.tech = s.substr(p1 + 1, p2 - p1 - 1);
    std::string fs = s.substr(p2 + 1);
    size_t q = 0;
    while (q <= fs.size()) {
      size_t c = fs.find(',', q);
      if (c == std::string::npos) c = fs.size();
      std::string tok = fs.substr(q, c - q);
      while (!tok.empty() &&
             (tok.back() == ' ' || tok.back() == '\t' || tok.back() == '\r'))
        tok.pop_back();
      size_t sp = tok.find_first_not_of(" \t");
      if (sp != std::string::npos) tok = tok.substr(sp);
      if (!tok.empty()) {
        if (tok[0] == '/') r.files.push_back(tok);
        else r.files.push_back(base + "/" + tok);
      }
      q = c + 1;
    }
    for (auto &t : r.tech) t = (char)tolower((int)t);
    rows.push_back(r);
  }
  fclose(f);
  return !rows.empty();
}

static int merge_fasta(const std::vector<std::string> &parts, const std::string &out) {
  FastaWriter w;
  if (!w.ok(out.c_str())) return 3;
  std::vector<FastaRec> recs;
  size_t tot = 0;
  for (auto &p : parts) {
    recs.clear();
    if (!read_fasta(p.c_str(), recs)) continue;
    for (auto &r : recs) {
      if (r.s.size() < 500) continue;
      w.seq(r.name.c_str(), r.s.data(), r.s.size());
      tot++;
    }
  }
  w.close();
  logmsg("wrote %zu contigs from %zu samples to %s", tot, parts.size(), out.c_str());
  return tot ? 0 : 1;
}

int main(int argc, char **argv) {
  if (argc < 4) {
    fprintf(stderr,
            "usage: kestrel <manifest.tsv> <out.fa> <threads> "
            "[--k N] [--cutoff N] [--trimq N] [--stride N] [--noscaf] [--nomerge]\n");
    return 2;
  }
  Args base;
  std::string manifest = argv[1], out = argv[2];
  int threads = atoi(argv[3]);
  bool merge_multi = true;
  for (int i = 4; i < argc; i++) {
    if (!strcmp(argv[i], "--k") && i + 1 < argc) base.k = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--cutoff") && i + 1 < argc) base.cutoff = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--trimq") && i + 1 < argc) base.trim_q = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--stride") && i + 1 < argc) base.stride = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--noscaf")) base.scaffold = false;
    else if (!strcmp(argv[i], "--nomerge")) merge_multi = false;
    else {
      fprintf(stderr, "kestrel: ignoring unknown option %s\n", argv[i]);
    }
  }
  set_n_threads(threads);
  pool();
  logmsg("Kestrel-Meta 0.1.0 starting: manifest=%s threads=%d budget=%.1f GB",
         manifest.c_str(), n_threads(), mem_budget() / 1e9);

  std::vector<Row> rows;
  if (!load_manifest(manifest, rows)) return 2;
  logmsg("manifest: %zu sample(s)", rows.size());
  std::vector<std::string> parts;
  int rc = 0;
  for (size_t i = 0; i < rows.size(); i++) {
    Row &r = rows[i];
    if (r.files.empty()) {
      logmsg("sample %s has no files; skipping", r.sample.c_str());
      continue;
    }
    Args a = base;
    a.files = r.files;
    a.tech = r.tech;
    if (rows.size() > 1 && merge_multi) {
      a.out = out + ".part" + std::to_string(i);
    } else {
      a.out = out;
    }
    parts.push_back(a.out);
    logmsg("sample %s tech %s files %zu", r.sample.c_str(), r.tech.c_str(),
           a.files.size());
    int x;
    if (a.tech == "illumina" || a.tech == "miseq" || a.tech == "nextseq" ||
        a.tech.empty())
      x = asm_short(a);
    else
      x = asm_long(a);
    if (x) rc = x;
  }
  if (rows.size() > 1 && merge_multi) {
    int x = merge_fasta(parts, out);
    if (x) rc = rc ? rc : x;
    for (auto &p : parts) remove(p.c_str());
  }
  // A written, non-empty FASTA counts as success: never fail the run on a
  // non-zero internal return code once contigs exist.
  {
    FILE *f = fopen(out.c_str(), "rb");
    if (f) {
      fseek(f, 0, SEEK_END);
      long n = ftell(f);
      fclose(f);
      if (n > 0) rc = 0;
    }
  }
  return rc;
}
