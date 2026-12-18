// Kestrel-Meta: core utilities implementation.
#include "common.h"


#include <cstdarg>
#include <ctime>
#include <sys/resource.h>
#include <sys/time.h>

static int g_threads = 0;

double wall_time() {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

void logmsg(const char *fmt, ...) {
  static std::mutex m;
  va_list ap;
  va_start(ap, fmt);
  char buf[1024];
  vsnprintf(buf, sizeof buf, fmt, ap);
  va_end(ap);
  std::lock_guard<std::mutex> lk(m);
  fprintf(stderr, "[%.1fs] %s\n", wall_time(), buf);
  fflush(stderr);
}

int n_threads() {
  if (g_threads == 0) {
    int n = (int)std::thread::hardware_concurrency();
    cpu_set_t set;
    CPU_ZERO(&set);
    if (sched_getaffinity(0, sizeof set, &set) == 0) {
      int c = CPU_COUNT(&set);
      if (c > 0) n = c;
    }
    if (n < 1) n = 1;
    const char *e = getenv("KM_THREADS");
    if (e) {
      int v = atoi(e);
      if (v > 0) n = v;
    }
    g_threads = n;
  }
  return g_threads;
}
void set_n_threads(int n) {
  if (n > 0) g_threads = n;
}

static uint64_t read_u64_file(const char *path, const char *key) {
  FILE *f = fopen(path, "r");
  if (!f) return 0;
  char line[512];
  uint64_t v = 0;
  size_t klen = strlen(key);
  while (fgets(line, sizeof line, f)) {
    if (!strncmp(line, key, klen)) {
      v = strtoull(line + klen, nullptr, 10);
      break;
    }
  }
  fclose(f);
  return v;
}

uint64_t mem_total_bytes() {
  uint64_t kb = read_u64_file("/proc/meminfo", "MemTotal:");
  return kb * 1024;
}
uint64_t mem_available_bytes() {
  uint64_t kb = read_u64_file("/proc/meminfo", "MemAvailable:");
  uint64_t tot = mem_total_bytes();
  if (!kb) return tot;
  return kb * 1024;
}

// Memory we allow ourselves: min(cgroup limit, MemTotal) * 0.72
uint64_t mem_budget() {
  const char *e = getenv("KM_MEM_GB");
  if (e) {
    double v = atof(e);
    if (v > 0) return (uint64_t)(v * 1e9);
  }
  uint64_t lim = mem_total_bytes();
  const char *paths[] = {"/sys/fs/cgroup/memory.max",
                         "/sys/fs/cgroup/memory/memory.limit_in_bytes"};
  for (const char *p : paths) {
    FILE *f = fopen(p, "r");
    if (!f) continue;
    char buf[64] = {0};
    if (fgets(buf, sizeof buf, f)) {
      if (strcmp(buf, "max\n") && strcmp(buf, "max")) {
        uint64_t v = strtoull(buf, nullptr, 10);
        if (v > (1ULL << 30) && (lim == 0 || v < lim)) lim = v;
      }
    }
    fclose(f);
  }
  if (lim == 0) lim = 8ULL << 30;
  double frac = 0.72;
  if (const char *fr = getenv("KM_MEM_FRAC")) frac = atof(fr);
  return (uint64_t)(lim * frac);
}

void *xmalloc(size_t n) {
  void *p = malloc(n);
  if (!p && n) {
    fprintf(stderr, "out of memory allocating %zu bytes\n", n);
    abort();
  }
  return p;
}
void *xcalloc(size_t n, size_t sz) {
  void *p = calloc(n, sz);
  if (!p && n) {
    fprintf(stderr, "out of memory allocating %zu bytes\n", n * sz);
    abort();
  }
  return p;
}
void *xrealloc(void *p, size_t n) {
  void *q = realloc(p, n);
  if (!q && n) {
    fprintf(stderr, "out of memory reallocating %zu bytes\n", n);
    abort();
  }
  return q;
}

void rss_report(const char *tag) {
  struct rusage ru;
  getrusage(RUSAGE_SELF, &ru);
  logmsg("rss %s: %.2f GB", tag, ru.ru_maxrss / 1e6);
}

thread_local bool g_in_pool = false;

int8_t B2[256];
static struct B2Init {
  B2Init() {
    for (int i = 0; i < 256; i++) B2[i] = 0;
    B2['A'] = B2['a'] = 0;
    B2['C'] = B2['c'] = 1;
    B2['G'] = B2['g'] = 2;
    B2['T'] = B2['t'] = 3;
    B2['N'] = B2['n'] = 0;
  }
} b2init_;

static Pool *g_pool = nullptr;
static std::once_flag g_pool_once;

void Pool::init(int t) {
  if (nt) return;
  nt = t;
  for (int i = 0; i + 1 < nt; i++)
    th.emplace_back([this, i] {
      g_in_pool = true;
      worker((uint32_t)i);
    });
}

void Pool::worker(uint32_t tid) {
  for (;;) {
    uint64_t i;
    {
      std::unique_lock<std::mutex> lk(mu);
      while (!quit && (fn == nullptr || nxt >= n)) cvw.wait(lk);
      if (quit) return;
      i = nxt++;
      inflight++;
    }
    (*fn)(i, tid);
    {
      std::lock_guard<std::mutex> lk(mu);
      inflight--;
      if (inflight == 0) cvm.notify_all();
    }
  }
}

void Pool::run(uint64_t n_, const std::function<void(uint64_t, uint32_t)> &f) {
  if (n_ == 0) return;
  if (nt <= 1) {
    for (uint64_t i = 0; i < n_; i++) f(i, 0);
    return;
  }
  {
    std::lock_guard<std::mutex> lk(mu);
    n = n_;
    nxt = 0;
    fn = &f;
  }
  cvw.notify_all();
  for (;;) {
    uint64_t i;
    {
      std::lock_guard<std::mutex> lk(mu);
      if (nxt >= n) break;
      i = nxt++;
      inflight++;
    }
    f(i, (uint32_t)(nt - 1));
    {
      std::lock_guard<std::mutex> lk(mu);
      inflight--;
      if (inflight == 0) cvm.notify_all();
    }
  }
  std::unique_lock<std::mutex> lk(mu);
  while (inflight > 0) cvm.wait(lk);
  fn = nullptr;
  n = 0;
}

Pool::~Pool() {
  {
    std::lock_guard<std::mutex> lk(mu);
    quit = true;
  }
  cvw.notify_all();
  for (auto &t : th) t.join();
}

Pool &pool() {
  std::call_once(g_pool_once, [] {
    g_pool = new Pool();
    g_pool->init(n_threads());
  });
  return *g_pool;
}
