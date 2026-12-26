#pragma once
#include "kernel.hpp"
namespace abfft::any {
unsigned smooth_modes(size_t n);
std::unique_ptr<Kernel> smooth_old(size_t n,bool interleaved,unsigned mode);
std::unique_ptr<Kernel> smooth(size_t n,bool interleaved,unsigned mode);
}
