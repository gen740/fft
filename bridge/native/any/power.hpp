#pragma once
#include "kernel.hpp"

namespace abfft::any {
// Enumerate the tiled power-of-two candidates. Returns 0 for unsupported sizes.
unsigned power_modes(size_t n);
std::unique_ptr<Kernel> power(size_t n,bool interleaved,unsigned mode);
std::unique_ptr<Kernel> power_old(size_t n,bool interleaved,unsigned mode);
}
