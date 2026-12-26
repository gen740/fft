// clang++ -O3 -std=c++20 -mcpu=native -ffp-contract=off next/example.cpp -o /tmp/fft65
#include "plan.hpp"
#include <algorithm>
#include <cstdio>
#include <memory>
#include <vector>

int main(){
    auto fft=std::make_unique<bridge65536::Scaled65536>();
    constexpr int n=bridge65536::Scaled65536::N;
    std::vector<double> r(n),i(n),out_r(n),out_i(n);
    r[n-1]=1.;
    fft->apply(r.data(),i.data(),out_r.data(),out_i.data());
    double worst=0;
    for(int k=0;k<n;++k){
        const double t=-2.*k/n;
        const double err=std::hypot(out_r[k]-__cospi(t),out_i[k]-__sinpi(t));
        if(!(err<1e-12))return 1;
        worst=std::max(worst,err);
    }
    std::printf("FFT %d, plan %zu bytes, x[N-1]=1: X[N/4]=%.12g%+.12gi, max error %.3g\n",
                n,sizeof(*fft),out_r[n/4],out_i[n/4],worst);
}
