#pragma once
#include "../kernel.hpp"

namespace abfft::any {
// Unnormalized positive-exponent DFT. Each buffer holds 2048 doubles.
// packed selects alternating real/imag doubles, otherwise two planes.
std::unique_ptr<Kernel> avx1024(bool packed);

// Mixed-radix candidates for powers of two from 64 through 65536.
// AVX1024 is mode zero at 1024. Other modes have plan-owned scratch.
// Each buffer holds 2*n doubles. Use one plan per concurrent execution.
unsigned avx_modes(size_t n);
std::unique_ptr<Kernel> avx_plan(size_t n, bool packed, unsigned mode);
// Fixed Intel Core i9-9880H schedules, restricted to 1024 or 65536.
// Input and output must be disjoint. Reuse one plan per worker.
std::unique_ptr<Kernel> tuned_x86(size_t n,bool packed);
}
