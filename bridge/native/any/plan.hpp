#pragma once
#include "kernel.hpp"
#include <vector>
namespace abfft::any {
// A plan is reusable by one worker. Both arrays have 2*n doubles, with no
// overlap. In split format x[j+n] is the imaginary part. Positive exponent.
struct Recipe {
    size_t n;
    bool packed;
    bool legacy;
    unsigned code;
    std::string name;
};
// Use the original two-lane index for a control even in a four-lane build.
std::unique_ptr<Kernel> narrow_plan(size_t n, bool packed, unsigned code);
std::vector<Recipe> candidates(size_t n, bool packed, bool legacy=false);
std::unique_ptr<Kernel> make_plan(const Recipe& recipe);
std::unique_ptr<Kernel> make_plan(size_t n, bool packed, bool legacy=false, unsigned code=0);
}
