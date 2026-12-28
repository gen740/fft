#ifndef POINTS
#include "reflect1024.hpp"
#else
#include "bridge/native/any/power.hpp"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fftw3.h>
#include <fstream>
#include <limits>
#include <numeric>
#include <pthread.h>
#include <random>
#include <string>
#include <vector>
#ifdef POINTS
constexpr int n = POINTS, gates = GATES;
#else
constexpr int n = 1024, gates = 21838;
#endif
using Buffer = std::array<double, 2 * n>;
alignas(128) Buffer input, output, ref;
alignas(128) double scratch[4 * n];
using Fn = void(const double *, double *, double *, bool);
#ifdef POINTS
#define CAT_(a, b) a##b
#define CAT(a, b) CAT_(a, b)
using KernelFn = void(const double *, double *, double *);
extern "C" {
Fn CAT(bridge, POINTS);
KernelFn CAT(reflect, POINTS), CAT(CAT(reflect, POINTS), _split);
}
void reflect(const double *x, double *y, double *t, bool packed) {
  (packed ? CAT(reflect, POINTS) : CAT(CAT(reflect, POINTS), _split))(x, y, t);
}
static std::unique_ptr<abfft::any::Kernel> tiled;
void tile(const double *x, double *y, double *, bool) { tiled->run(x, y); }
#else
extern "C" {
Fn full, fast_tile, all_tile;
void initial1024(const double *, double *, double *);
}
void reflect(const double *x, double *y, double *t, bool packed) {
  (packed ? reflect1024 : reflect1024_split)(x, y, t);
}
void initial(const double *x, double *y, double *t, bool packed) {
  assert(packed);
  initial1024(x, y, t);
}
#endif
static fftw_plan make(bool packed, unsigned mode) {
  auto x = input.data(), y = output.data();
  fftw_iodim dim{n, 1, 1};
  auto flags = mode | FFTW_PRESERVE_INPUT;
  auto p = packed ? fftw_plan_dft_1d(n, (fftw_complex *)x, (fftw_complex *)y,
                                     FFTW_BACKWARD, flags)
                  : fftw_plan_guru_split_dft(1, &dim, 0, nullptr, x + n, x,
                                             y + n, y, flags);
  assert(p);
  return p;
}
double check() {
  double e = 0, s = 0;
  for (int j = 0; j < 2 * n; j++) {
    e += (ref[j] - output[j]) * (ref[j] - output[j]);
    s += ref[j] * ref[j];
  }
  auto r = std::sqrt(e / s);
  assert(r < 1e-12);
  return r;
}
int pos(int i, bool packed) { return packed ? i : i / 2 + n * (i % 2); }
void verify(const char *path) {
  std::ifstream f(path);
  struct Op {
    int x, y;
    double c;
  };
  std::vector<Op> prog(gates);
  for (auto &o : prog)
    f >> o.x >> o.y >> o.c;
  std::array<int, 2 * n> dest;
  for (auto &q : dest)
    f >> q;
  assert(f);
  std::vector<double> w(2 * n + gates + 1);
  printf("layout,bases,random,max_abs_basis,max_rel_l2,scalar_mismatches\n");
  for (bool packed : {true, false}) {
    std::mt19937_64 rng(740123);
    auto plan = make(packed, FFTW_ESTIMATE);
    double worst = 0, absmax = 0;
    for (int j = 0; j < 2 * n + 32; j++) {
      for (int i = 0; i < 2 * n; i++) {
        double x = j < 2 * n ? double(i == j)
                             : std::uniform_real_distribution<>(-1., 1.)(rng);
        w[i + 1] = input[pos(i, packed)] = x;
      }
      auto original = input;
      int i = 2 * n + 1;
      for (auto o : prog)
        w[i++] = std::fma(w[o.y], o.c, o.x < 0 ? -w[-o.x] : w[o.x]);
      fftw_execute(plan);
      ref = output;
      output.fill(std::numeric_limits<double>::quiet_NaN());
      reflect(input.data(), output.data(), scratch, packed);
      assert(input == original);
      for (int k = 0; k < 2 * n; k++) {
        assert(output[pos(k, packed)] == w[dest[k]]);
        if (j < 2 * n)
          absmax = std::max(absmax, std::abs(output[k] - ref[k]));
      }
      worst = std::max(worst, check());
    }
    printf("%s,%d,32,%.12g,%.12g,0\n", packed ? "interleaved" : "split", 2 * n,
           absmax, worst);
    fftw_destroy_plan(plan);
  }
}
struct Method {
  const char *name;
  Fn *fn = nullptr;
  fftw_plan fft = nullptr;
  void run(bool packed) const {
    if (fft)
      fftw_execute(fft);
    else
      fn(input.data(), output.data(), scratch, packed);
  }
};
static uint64_t now() { return clock_gettime_nsec_np(CLOCK_UPTIME_RAW); }
int main(int argc, char **argv) {
  assert(argc >= 2);
  if (std::string(argv[1]) == "check") {
    assert(argc == 3);
    verify(argv[2]);
    return 0;
  }
#ifdef POINTS
  assert(argc == 7);
#else
  assert(argc == 5);
#endif
  bool packed = std::string(argv[1]) == "interleaved";
  unsigned seed = std::stoul(argv[2]);
  int rounds = atoi(argv[3]), loops = atoi(argv[4]);
  int status = pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
  assert(status == 0);
  std::mt19937_64 rng(seed);
#ifdef POINTS
  tiled = abfft::any::power(n, packed, std::stoul(argv[5]));
  assert(tiled && tiled->label() == argv[6]);
  std::vector<Method> methods = {
      {"reflect", reflect}, {"bridge", CAT(bridge, POINTS)}, {"tile", tile}};
#else
  std::vector<Method> methods = {{"reflect", reflect},
                                 {"bridge", full},
                                 {"bridge_tile", all_tile},
                                 {"fast_tile", fast_tile}};
  if (packed)
    methods.push_back({"initial", initial});
#endif
  const unsigned flags[] = {FFTW_ESTIMATE, FFTW_MEASURE, FFTW_PATIENT,
                            FFTW_EXHAUSTIVE};
  const char *names[] = {"estimate", "measure", "patient", "exhaustive"};
  std::vector<int> modes{0, 1, 2, 3};
  std::shuffle(modes.begin(), modes.end(), rng);
  for (int j : modes) {
    fftw_forget_wisdom();
    auto start = now();
    auto p = make(packed, flags[j]);
    fprintf(stderr, "%s,%s,%u,%s,%.6f\n", fftw_version, argv[1], seed, names[j],
            (now() - start) / 1e6);
    methods.push_back({names[j], nullptr, p});
  }
  std::vector<int> order(methods.size());
  std::iota(order.begin(), order.end(), 0);
  for (int round = -1; round < rounds; round++) {
    for (auto &a : input)
      a = std::uniform_real_distribution<>(-1., 1.)(rng);
    auto original = input;
    for (auto &m : methods)
      if (std::string(m.name) == "estimate") {
        m.run(packed);
        ref = output;
      }
    std::shuffle(order.begin(), order.end(), rng);
    int slot = 0;
    for (int j : order) {
      auto &m = methods[j];
      output.fill(std::numeric_limits<double>::quiet_NaN());
      for (int k = 0; k < 128; k++)
        m.run(packed);
      auto start = now();
      for (int k = 0; k < loops; k++)
        m.run(packed);
      auto stop = now();
      assert(input == original);
      double error = check();
      if (round >= 0)
        printf("%s,%u,%d,%d,%s,%d,%.9f,%.9g\n", argv[1], seed, round, slot++,
               m.name, loops, double(stop - start) / loops, error);
    }
  }
  for (auto &m : methods)
    if (m.fft)
      fftw_destroy_plan(m.fft);
}
