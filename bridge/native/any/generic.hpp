#pragma once
#include "kernel.hpp"
#include <vector>
namespace abfft::any {
std::unique_ptr<Kernel> mixed(size_t n,bool packed,bool legacy,std::vector<int> radices,bool absorb);
}
