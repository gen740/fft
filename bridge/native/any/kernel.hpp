#pragma once
#include <cstddef>
#include <string>
#include <memory>
namespace abfft::any {
using std::size_t;
struct Kernel {
    virtual ~Kernel()=default;
    virtual void run(const double* src,double* dst)=0;
    virtual std::string label() const=0;
};
}
