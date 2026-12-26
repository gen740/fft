#include "exact.hpp"
#include <selection.hpp>
#include <fft1024.hpp>
#include <Accelerate/Accelerate.h>
#include <fftw3.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <iostream>
#include <iomanip>
#include <memory>
#include <numeric>
#include <pthread.h>
#include <random>

using Clock=std::chrono::steady_clock;
static double ns(Clock::time_point start){return std::chrono::duration<double,std::nano>(Clock::now()-start).count();}
struct Entry {
    std::string name;
    std::function<void()> run;
    double setup;
    unsigned loops=1;
    double err=0;
};
constexpr int n=1024;
alignas(128) static double x[2*n],y[2*n],ref[2*n],saved[2*n];
static std::vector<Entry> methods;
template<class T> void add(const char* name){
    auto t=Clock::now();
    auto p=std::make_shared<T>();
    double setup=ns(t);
    methods.push_back({name,[p]{p->transform(x,x+n,y,y+n);},setup});
}
#ifdef RAW
extern "C" void tree1(const double*,double*);
extern "C" void bridge1(const double*,double*);
#endif
void validate(std::mt19937_64& rng,int test){
    for(auto& d:x)d=test==0?0.:std::uniform_real_distribution<double>(-1,1)(rng);
    if(!test)x[n-1]=1;
    std::copy_n(x,2*n,saved);
    for(int k=0;k<n;++k){
        double a=0,b=0,ca=0,cb=0;
        for(int j=0;j<n;++j){
            double t=2.*((j*k)&(n-1))/n,c=__cospi(t),s=__sinpi(t);
            double u=(x[j]*c-x[j+n]*s)-ca,v=(x[j]*s+x[j+n]*c)-cb;
            ca=((a+u)-a)-u;cb=((b+v)-b)-v;
            a+=u;b+=v;
        }
        ref[k]=a;ref[k+n]=b;
    }
    auto total=std::inner_product(ref,ref+2*n,ref,0.);
    for(auto& m:methods){
        std::fill_n(y,2*n,NAN);m.run();
        double e=0;
        for(int i=0;i<2*n;++i)e+=(ref[i]-y[i])*(ref[i]-y[i]);
        auto err=std::sqrt(e/total);
        if(!(err<1e-13)||memcmp(x,saved,sizeof x))throw std::runtime_error(m.name);
        m.err=std::max(m.err,err);
    }
}
int main(int argc,char** argv){
    if(argc!=4||pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0))return 2;
    auto seed=std::stoul(argv[1]),rounds=std::stoul(argv[2]);
    double duration=std::stod(argv[3])*1e6;
    std::mt19937_64 rng(seed);
    auto t=Clock::now();
    fftw_iodim dim{n,1,1};
    auto plan=fftw_plan_guru_split_dft(1,&dim,0,nullptr,x+n,x,y+n,y,FFTW_PATIENT|FFTW_PRESERVE_INPUT);
    if(!plan)return 3;
    methods.push_back({"fftw",[plan]{fftw_execute(plan);},ns(t)});
    t=Clock::now();
    auto dsp=vDSP_create_fftsetupD(10,kFFTRadix2);
    if(!dsp)return 3;
    methods.push_back({"vdsp",[dsp]{
        DSPDoubleSplitComplex in{x,x+n},out{y,y+n};
        vDSP_fft_zopD(dsp,&in,1,&out,1,10,FFT_INVERSE);
    },ns(t)});
    add<fmafft::FFT1024>("old");
    add<fmafft::FFT1024AllDiamond>("old_all");
    add<abfft::Exact1024>("exact");
    add<tiled::Fast1024>("fused");
    add<tiled::AllBridge1024>("fused_all");
    add<abfft::Learned0>("learned");
    add<abfft::Learned1>("learned_all");
    if constexpr(!std::is_same_v<abfft::Dedicated0,abfft::Learned0>)add<abfft::Dedicated0>("dedicated");
    if constexpr(!std::is_same_v<abfft::Dedicated1,abfft::Learned1>)add<abfft::Dedicated1>("dedicated_all");
    add<abfft::Selected<0,0>>("unscaled");
    add<abfft::Selected<1,0>>("unscaled_all");
    add<tiled::Plan<8,8,16,0,0,0,15>>("ordinary");
#ifdef RAW
    methods.push_back({"old_scalar",[]{tree1(x,y);},0});
    methods.push_back({"new_scalar",[]{bridge1(x,y);},0});
#endif
    for(int i=0;i<3;++i)validate(rng,i);
    auto time=[](Entry& m){
        auto start=Clock::now();
        for(unsigned i=0;i<m.loops;++i)m.run();
        return ns(start);
    };
    for(auto& m:methods){
        while(time(m)<duration/8)m.loops*=2;
        m.loops=std::max(2u,unsigned(m.loops*duration/time(m)));
    }
    std::vector<int> order(methods.size());
    std::iota(order.begin(),order.end(),0);
    std::cout<<std::setprecision(11);
    for(unsigned r=0;r<rounds;++r){
        std::shuffle(order.begin(),order.end(),rng);
        unsigned position=0;
        for(auto j:order){
            auto& m=methods[j];
            double elapsed=time(m);
            if(memcmp(x,saved,sizeof x))return 4;
            std::cout<<seed<<','<<r<<','<<position++<<','<<m.name<<','<<m.loops<<','
                     <<elapsed/m.loops<<','<<m.err<<','<<m.setup<<'\n';
        }
    }
    fftw_destroy_plan(plan);
    vDSP_destroy_fftsetupD(dsp);
}
