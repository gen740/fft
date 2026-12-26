#pragma once
// Saved FFT configurations. Include just selection.hpp for the 1024-point API.
#include "selection.hpp"
#include "large/next/plan.hpp"
namespace abfft {
using FFT1024 = Learned0;
using Bridge1024 = Learned1;

// The 65536-point plan includes scratch space. Allocate it once per worker.
class FFT65536 {
    bridge65536::Scaled65536 impl;
public:
    void transform(const double* r,const double* i,double* out_r,double* out_i) {
        impl.apply(r,i,out_r,out_i);
    }
    void transform_interleaved(const double* x,double* y) {
        impl.apply<true>(x,nullptr,y,nullptr);
    }
    void transform(const std::complex<double>* x,std::complex<double>* y) {
        transform_interleaved(reinterpret_cast<const double*>(x),reinterpret_cast<double*>(y));
    }
};
}
