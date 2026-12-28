#include "bridge/native/exact.hpp"
#include "bridge/native/fft.hpp"
#include <arm_neon.h>
static const abfft::Exact1024 exact;
static const abfft::FFT1024 fast;
static const abfft::Bridge1024 all_bridge;
extern "C" void full(const double *x, double *y, double *t, bool packed) {
  if (!packed)
    return exact.transform(x, x + 1024, y, y + 1024);
  for (int j = 0; j < 1024; j += 2) {
    auto v = vld2q_f64(x + 2 * j);
    vst1q_f64(t + j, v.val[0]);
    vst1q_f64(t + j + 1024, v.val[1]);
  }
  exact.transform(t, t + 1024, t + 2048, t + 3072);
  for (int j = 0; j < 1024; j += 2)
    vst2q_f64(y + 2 * j, (float64x2x2_t{{vld1q_f64(t + 2048 + j),
                                         vld1q_f64(t + 3072 + j)}}));
}
template <class P>
void run(const P &p, const double *x, double *y, bool packed) {
  if (packed)
    p.transform_interleaved(x, y);
  else
    p.transform(x, x + 1024, y, y + 1024);
}
extern "C" void fast_tile(const double *x, double *y, double *, bool packed) {
  run(fast, x, y, packed);
}
extern "C" void all_tile(const double *x, double *y, double *, bool packed) {
  run(all_bridge, x, y, packed);
}
