#pragma once
#include "tiled/plan.hpp"
#include "complex_io.hpp"
#include <complex>
namespace abfft {
using tiled::Z;
using tiled::V;
using tiled::A;
#include "stages.hpp"

// Separate entry points let us time 64*64 combinations with O(64) code size.
template<int First,int M> struct Head {
    alignas(128) Stage<M> mid[8];
    Head(){for(int s=0;s<8;++s)mid[s].setup(2*s,128);}
    template<bool Packed=false>
    __attribute__((noinline)) void run(const double* __restrict r,const double* __restrict i,
                                      Z* __restrict buf) const {
        for(int p=0;p<8;p+=2){
            alignas(128) Z tmp[2][8][8];
            for(int q=0;q<8;++q){
                auto y=tiled::local<16,First>([&](int j){
                    if constexpr(Packed) return interleaved::load<Z>(r,p+8*q+64*j);
                    else return tiled::load(r,i,p+8*q+64*j);
                });
                #pragma clang loop unroll(full)
                for(int s=0;s<8;++s){
                    tmp[0][s][q]=tiled::low(y[s*2],y[s*2+1]);
                    tmp[1][s][q]=tiled::high(y[s*2],y[s*2+1]);
                }
            }
            for(int a=0;a<2;++a)for(int s=0;s<8;++s){
                auto y=mid[s].run([&](int q){return tmp[a][s][q];});
                #pragma clang loop unroll(full)
                for(int h=0;h<8;++h)buf[(8*h+s)*8+p+a]=y[h];
            }
        }
    }
};
template<int M> struct Tail {
    alignas(128) Stage<M> last[64];
    Tail(){for(int j=0;j<64;++j)last[j].setup(2*j,1024);}
    template<bool Packed=false>
    __attribute__((noinline)) void run(const Z* __restrict buf,double* __restrict a,
                                      double* __restrict b) const {
        for(int j=0;j<64;++j){
            auto y=last[j].run([&](int p){return buf[8*j+p];});
            #pragma clang loop unroll(full)
            for(int h=0;h<8;++h){
                if constexpr(Packed) interleaved::store(a,128*h+2*j,y[h]);
                else tiled::store(a,b,128*h+2*j,y[h]);
            }
        }
    }
};
template<int First,int Code> struct Selected {
    Head<First,Code&63> head;
    Tail<(Code>>6)> tail;
    void transform(const double* r,const double* i,double* a,double* b) const {
        alignas(128) Z buf[512];
        head.run(r,i,buf);
        tail.run(buf,a,b);
    }
    void transform_interleaved(const double* x,double* y) const {
        alignas(128) Z buf[512];
        head.template run<true>(x,nullptr,buf);
        tail.template run<true>(buf,y,nullptr);
    }
    void transform(const std::complex<double>* x,std::complex<double>* y) const {
        transform_interleaved(reinterpret_cast<const double*>(x),reinterpret_cast<double*>(y));
    }
};
}
