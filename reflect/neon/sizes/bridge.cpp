// Compile once per size with -include pointing at the generated Bridge header.
#include <arm_neon.h>
#define CAT_(a, b) a##b
#define CAT(a, b) CAT_(a, b)
extern "C" void CAT(bridge, POINTS)(const double *x, double *y, double *t,
                                    bool packed) {
  constexpr int n = POINTS;
  static const abfft::CAT(Exact, POINTS) exact;
  if (!packed)
    return exact.transform(x, x + n, y, y + n);
  for (int j = 0; j < n; j += 2) {
    auto v = vld2q_f64(x + 2 * j);
    vst1q_f64(t + j, v.val[0]);
    vst1q_f64(t + j + n, v.val[1]);
  }
  exact.transform(t, t + n, t + 2 * n, t + 3 * n);
  for (int j = 0; j < n; j += 2)
    vst2q_f64(y + 2 * j, (float64x2x2_t{{vld1q_f64(t + 2 * n + j),
                                         vld1q_f64(t + 3 * n + j)}}));
}
