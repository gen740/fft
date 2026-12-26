#include <Accelerate/Accelerate.h>
#include <fftw3.h>
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <functional>
#include <numeric>
#include <pthread.h>
#include <random>
#include <vector>
#include "variants.hpp"

using Clock=std::chrono::steady_clock;
using Split=DSPDoubleSplitComplex;
struct Entry {
    const char* name;
    unsigned ops;
    std::function<void()> run;
    double prep=0,error=0;
    unsigned loops=1;
};

static double elapsed(Clock::time_point t){
    return std::chrono::duration<double>(Clock::now()-t).count();
}

int main(int argc,char** argv){
    if(argc!=5)return 2;
    if(pthread_set_qos_class_self_np(QOS_CLASS_UTILITY,0))return 3;
    unsigned seed=std::stoul(argv[1]),b=std::stoul(argv[2]),rounds=std::stoul(argv[3]);
    double target=std::stod(argv[4])*.001;
    unsigned n=1u<<m;
    assert((b==1||b==2)&&n>=8&&n<=1024&&target>0&&rounds>0);
    alignas(128) double data[4096]{},dest[4096]{},ref[4096]{},saved[4096]{};
    std::mt19937_64 rng(seed);
    std::vector<Entry> methods;
    for(auto v:variants)if(v.batch==b){
        methods.push_back({v.name,v.ops,[&,v]{v.code(data,dest);}});
    }
    auto t=Clock::now();
    auto vd=vDSP_create_fftsetupD(m,kFFTRadix2);
    assert(vd);
    auto dsp=[&]{
        Split x{data,data+b*n},y{dest,dest+b*n};
        if(b==1)vDSP_fft_zopD(vd,&x,1,&y,1,m,FFT_INVERSE);
        else vDSP_fftm_zopD(vd,&x,b,1,&y,b,1,m,b,FFT_INVERSE);
    };
    methods.push_back({"vdsp",0,dsp,elapsed(t)*1000});
    t=Clock::now();
    fftw_iodim dim{int(n),int(b),int(b)},batch{int(b),1,1};
    fftw_plan plan=fftw_plan_guru_split_dft(1,&dim,b==2,&batch,data+b*n,data,dest+b*n,dest,
                                              FFTW_PATIENT|FFTW_PRESERVE_INPUT);
    assert(plan);
    methods.push_back({"fftw",0,[&]{fftw_execute(plan);},elapsed(t)*1000});
    auto size=2*n*b;
    for(unsigned i=0;i<size;++i)data[i]=std::uniform_real_distribution<double>(-1,1)(rng);
    std::copy_n(data,size,saved);
    for(unsigned lane=0;lane<b;++lane)for(unsigned k=0;k<n;++k){
        double re=0,im=0;
        for(unsigned i=0;i<n;++i){
            unsigned at=i*b+lane;
            double t=2.*((i*k)&(n-1))/n,c=__cospi(t),s=__sinpi(t);
            re+=data[at]*c-data[n*b+at]*s;
            im+=data[at]*s+data[n*b+at]*c;
        }
        ref[k*b+lane]=re;
        ref[n*b+k*b+lane]=im;
    }
    double total=std::inner_product(ref,ref+size,ref,0.);
    auto measure=[&](Entry& method){
        auto begin=Clock::now();
        for(unsigned j=0;j<method.loops;++j)method.run();
        return elapsed(begin);
    };
    for(auto& method:methods){
        std::fill_n(dest,size,NAN);
        method.run();
        double err=0;
        for(unsigned i=0;i<size;++i)err+=std::pow(ref[i]-dest[i],2);
        method.error=std::sqrt(err/total);
        if(!(method.error<1.e-13)){
            std::fprintf(stderr,"%s n=%u batch=%u err=%g\n",method.name,n,b,method.error);
            return 4;
        }
        assert(!std::memcmp(data,saved,size*sizeof(double)));
        while(measure(method)<target/3)method.loops*=2;
        method.loops*=2;
    }
    std::vector<unsigned> order(methods.size());
    std::iota(order.begin(),order.end(),0);
    for(unsigned r=0;r<rounds;++r){
        std::shuffle(order.begin(),order.end(),rng);
        for(unsigned i=0;i<order.size();++i){
            auto& method=methods[order[i]];
            auto seconds=measure(method);
            assert(!std::memcmp(data,saved,size*sizeof(double)));
            std::printf("%u,%u,%u,%u,%u,%s,%u,%u,%.6f,%.9g,%.9g\n",n,b,seed,r,i,method.name,
                        method.ops,method.loops,seconds*1.e9/(method.loops*b),method.error,method.prep);
        }
    }
    fftw_destroy_plan(plan);
    vDSP_destroy_fftsetupD(vd);
}
