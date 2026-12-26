// Quick local smoke test. The archived paired experiment uses bench.cpp.
#include "fft.hpp"
#include <Accelerate/Accelerate.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <pthread.h>
#include <random>
#include <vector>
template<unsigned M,class FFT>
int run(const char* name){
    constexpr unsigned n=1u<<M;
    auto fft=std::make_unique<FFT>();
    auto dsp=vDSP_create_fftsetupD(M,kFFTRadix2);
    if(!dsp)return 1;
    std::vector<double> r(n),i(n),a(n),b(n);
    std::mt19937_64 rng(3471);
    for(auto* v:{&r,&i})for(auto& x:*v)x=std::uniform_real_distribution<double>(-1,1)(rng);
    auto mine=[&]{fft->transform(r.data(),i.data(),a.data(),b.data());};
    auto other=[&]{
        DSPDoubleSplitComplex input{r.data(),i.data()},output{a.data(),b.data()};
        vDSP_fft_zopD(dsp,&input,1,&output,1,M,FFT_INVERSE);
    };
    auto re=r,im=i;
    other();
    auto x=a,y=b;
    mine();
    double err=0,total=0;
    for(unsigned j=0;j<n;++j){
        err+=(x[j]-a[j])*(x[j]-a[j])+(y[j]-b[j])*(y[j]-b[j]);
        total+=x[j]*x[j]+y[j]*y[j];
    }
    double rel=std::sqrt(err/total);
    if(!(rel<1e-13)||r!=re||i!=im)return 2;
    auto time=[](auto& call){
        constexpr unsigned reps=M==10?2500:14;
        auto t=std::chrono::steady_clock::now();
        for(unsigned j=0;j<reps;++j)call();
        return std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count()/reps;
    };
    std::array<double,11> left,right,ratio;
    for(int j=0;j<11;++j){
        if(rng()&1){left[j]=time(mine);right[j]=time(other);}
        else{right[j]=time(other);left[j]=time(mine);}
        ratio[j]=right[j]/left[j];
    }
    auto med=[](auto a){std::sort(a.begin(),a.end());return a[5];};
    std::printf("%-12s %8.3f us    vDSP %8.3f us    paired %.3fx    relative L2 %.3g\n",
                name,med(left),med(right),med(ratio),rel);
    vDSP_destroy_fftsetupD(dsp);
    return 0;
}
int main(){
    if(pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0))return 1;
    return run<10,abfft::FFT1024>("FFT1024")||
           run<10,abfft::Bridge1024>("Bridge1024")||
           run<16,abfft::FFT65536>("FFT65536");
}
