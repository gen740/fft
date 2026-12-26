#pragma once
#include <arm_neon.h>

// These are the only layout conversions. Each load/store handles two
// consecutive complex samples. No extra pass over the input or output.
namespace abfft::interleaved {
template<class Z>
inline Z load(const double* x, int k) {
    const auto v = vld2q_f64(x + 2*k);
    return {v.val[0], v.val[1]};
}
template<class Z>
inline void store(double* x, int k, Z v) {
    const float64x2x2_t pair = {{v.r, v.i}};
    vst2q_f64(x + 2*k, pair);
}
}
