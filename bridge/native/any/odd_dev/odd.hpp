#pragma once
#include "../kernel.hpp"
namespace abfft::any {
unsigned odd_modes(size_t n);
std::unique_ptr<Kernel> odd(size_t n,bool packed,unsigned mode);
}
