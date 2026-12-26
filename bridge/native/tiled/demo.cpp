// clang++ -std=c++20 -O3 -mcpu=native -ffp-contract=off demo.cpp -o /tmp/tiled-demo
#include "plan.hpp"
#ifdef CHECK_SELECTION
#include "../selection.hpp"
#endif
#include <algorithm>
#include <cstdio>
#include <cstring>

constexpr int N=1024;
struct alignas(128) Buffer {double r[N],i[N];};

template<class Plan>
bool check(const char* name) {
    Plan fft;
    Buffer x{},y{},root{};
    for(int k=0;k<N;k++){
        root.r[k]=__cospi(2.*k/N);
        root.i[k]=__sinpi(2.*k/N);
    }
    double max_abs=0,max_rel=0;
    for(int b=0;b<2*N;b++){
        double& source=(b>=N?x.i:x.r)[b%N];
        source=1.;
        const Buffer saved=x;
        fft.transform(x.r,x.i,y.r,y.i);
        if(std::memcmp(&x,&saved,sizeof(x)))return false;
        double sum=0;
        for(int k=0;k<N;k++){
            // i * omega^(b*k) is omega^(b*k+N/4).
            const int t=(b*k+(b>=N?N/4:0))%N;
            const double dr=y.r[k]-root.r[t],di=y.i[k]-root.i[t],e=dr*dr+di*di;
            if(!std::isfinite(e))return false;
            sum+=e;
            max_abs=std::max(max_abs,e);
        }
        max_rel=std::max(max_rel,sum/N);
        source=0.;
    }
    max_rel=std::sqrt(max_rel);
    max_abs=std::sqrt(max_abs);
    std::printf("%s,%d,%.12g,%.12g\n",name,2*N,max_abs,max_rel);
    return max_abs<1.e-13 && max_rel<1.e-13;
}
int main(){
    std::puts("method,real_basis_inputs,max_abs_complex,max_relative_l2");
    return
#ifdef CHECK_SELECTION
           check<abfft::Learned0>("Learned0") &&
           check<abfft::Learned1>("Learned1") &&
           check<abfft::Dedicated0>("Dedicated0") &&
           check<abfft::Dedicated1>("Dedicated1") &&
#endif
           check<tiled::Fast1024>("Fast1024") &&
           check<tiled::AllBridge1024>("AllBridge1024") ? 0 : 1;
}
