// clang++ -O3 -std=c++20 -mcpu=native -ffp-contract=off example.cpp -o /tmp/bridge65
#include "plan.hpp"
#include <cstdio>
#include <memory>
#include <vector>
int main(){
    using FFT=bridge65536::FFT65536;
    auto fft=std::make_unique<FFT>();
    std::vector<double> r(FFT::N),i(FFT::N),out_r(FFT::N),out_i(FFT::N);
    r[1]=1;
    fft->apply(r.data(),i.data(),out_r.data(),out_i.data());
    double worst=0;
    for(int k=0;k<FFT::N;++k){
        double t=2.*k/FFT::N;
        double err=std::hypot(out_r[k]-__cospi(t),out_i[k]-__sinpi(t));
        if(!(err<1e-12))return 1;
        if(err>worst)worst=err;
    }
    std::printf("FFT %d, plan %zu bytes, x[1]=1: X[N/4]=%.12g%+.12gi, max error %.3g\n",
                FFT::N,sizeof(FFT),out_r[FFT::N/4],out_i[FFT::N/4],worst);
}
