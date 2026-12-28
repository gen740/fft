#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <ctime>
#include <pthread.h>
#include <random>
using Fn = void(const double *, double *, double *);
extern "C" {
Fn copy0, copy1, copy2, copy3, copy4, copy5;
}
int main() {
  assert(pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0) == 0);
  alignas(128) double input[1024], scratch[2048];
  alignas(128) std::array<double, 1024> out, ref;
  std::mt19937_64 rng(7123);
  for (auto &x : input)
    x = std::uniform_real_distribution<>(-1., 1.)(rng);
  Fn *funcs[] = {copy0, copy1, copy2, copy3, copy4, copy5};
  copy0(input, ref.data(), scratch);
  for (auto f : funcs) {
    f(input, out.data(), scratch);
    assert(out == ref);
  }
  std::array<int, 6> sizes{1, 2, 3, 4, 5, 6};
  std::puts("round,copies,ns");
  for (int round = -1; round < 21; round++) {
    std::shuffle(sizes.begin(), sizes.end(), rng);
    for (int k : sizes) {
      Fn *order[60];
      for (int j = 0; j < 60; j++)
        order[j] = funcs[j % k];
      auto repeat = [&](int loops) {
        for (int t = 0; t < loops; t++)
          for (auto f : order)
            f(input, out.data(), scratch);
      };
      repeat(3);
      auto start = clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
      repeat(60);
      auto elapsed = clock_gettime_nsec_np(CLOCK_UPTIME_RAW) - start;
      if (round >= 0)
        std::printf("%d,%d,%.6f\n", round, k, double(elapsed) / 3600);
    }
  }
}
