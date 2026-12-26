#include "tile.hpp"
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
using Clock=std::chrono::steady_clock;
using Split=DSPDoubleSplitComplex;
struct Entry {const char* name;std::function<void()> run;double error=0;unsigned loops=1;};
static double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
int main(int argc,char** argv){
    if(argc!=4)return 2;
    if(pthread_set_qos_class_self_np(QOS_CLASS_UTILITY,0))return 3;
    unsigned seed=std::stoul(argv[1]),rounds=std::stoul(argv[2]);
    double target=std::stod(argv[3])*.001;
    constexpr unsigned n=1024;
    alignas(128) double data[2*n]{},dest[2*n]{},ref[2*n]{},saved[2*n]{};
    tile::E1024 t8;
    std::mt19937_64 rng(seed);
    std::vector<Entry> methods;
    #define T8(a,b,c) methods.push_back({"ct8_" #a #b #c,[&]{t8.x8<a,b,c>(data,data+n,dest,dest+n);}})
    T8(0,0,0);T8(1,0,0);T8(0,1,0);T8(0,0,1);T8(1,1,0);T8(1,0,1);T8(0,1,1);T8(1,1,1);
    #ifdef EXPLORE_LAYOUT
    #define TEST(P,Q,R,A,B,C) tile::Three1024<P,Q,R,A,B,C> v##P##Q##R##A##B##C; methods.push_back({"ct" #P "_" #Q "_" #R "_" #A #B #C,[&]{v##P##Q##R##A##B##C.run(data,data+n,dest,dest+n);}})
    TEST(16,8,8,1,1,1); TEST(16,8,8,0,0,1); TEST(16,8,8,0,0,0);
    TEST(8,8,16,1,1,1); TEST(8,8,16,0,0,1); TEST(8,8,16,0,0,0);
    TEST(4,8,32,1,1,1); TEST(4,8,32,0,0,0);
    TEST(8,4,32,1,1,1); TEST(8,4,32,0,0,0);
    TEST(4,32,8,1,1,1); TEST(4,32,8,0,0,0);
    TEST(8,32,4,1,1,1); TEST(8,32,4,0,0,0);
    TEST(32,8,4,1,1,1); TEST(32,8,4,0,0,0);
    TEST(32,4,8,1,1,1); TEST(32,4,8,0,0,0);
    TEST(4,16,16,1,1,1); TEST(4,16,16,0,0,0);
    TEST(16,4,16,1,1,1); TEST(16,4,16,0,0,0);
    TEST(16,16,4,1,1,1); TEST(16,16,4,0,0,0);
    #endif
    auto vd=vDSP_create_fftsetupD(10,kFFTRadix2);
    assert(vd);
    methods.push_back({"vdsp",[&]{Split x{data,data+n},y{dest,dest+n};vDSP_fft_zopD(vd,&x,1,&y,1,10,FFT_INVERSE);}});
    fftw_iodim dim{int(n),1,1};
    fftw_plan plan=fftw_plan_guru_split_dft(1,&dim,0,nullptr,data+n,data,dest+n,dest,FFTW_PATIENT|FFTW_PRESERVE_INPUT);
    assert(plan);
    methods.push_back({"fftw",[&]{fftw_execute(plan);}});
    auto verify=[&](bool random){
        for(unsigned j=0;j<2*n;++j)data[j]=random?std::uniform_real_distribution<double>(-1,1)(rng):0.;
        if(!random)data[n-1]=1.;
        std::copy_n(data,2*n,saved);
        for(unsigned k=0;k<n;++k){
            long double re=0,im=0;
            for(unsigned j=0;j<n;++j){
                double t=2.*((j*k)&(n-1))/n,c=__cospi(t),s=__sinpi(t);
                re+=(long double)data[j]*c-(long double)data[n+j]*s;
                im+=(long double)data[j]*s+(long double)data[n+j]*c;
            }
            ref[k]=re;ref[n+k]=im;
        }
        double total=std::inner_product(ref,ref+2*n,ref,0.);
        for(auto& method:methods){
            std::fill_n(dest,2*n,NAN);method.run();double err=0;
            for(unsigned j=0;j<2*n;++j)err+=std::pow(ref[j]-dest[j],2);
            method.error=std::max(method.error,std::sqrt(err/total));
            if(!(std::sqrt(err/total)<1.e-13)){
                std::fprintf(stderr,"%s err=%g\n",method.name,std::sqrt(err/total));std::exit(4);
            }
            assert(!std::memcmp(data,saved,sizeof(data)));
        }
    };
    verify(false); verify(true); verify(true);
    auto measure=[&](Entry& method){auto begin=Clock::now();for(unsigned j=0;j<method.loops;++j)method.run();return elapsed(begin);};
    for(auto& method:methods){while(measure(method)<target/3)method.loops*=2;method.loops*=2;}
    std::vector<unsigned> order(methods.size());std::iota(order.begin(),order.end(),0);
    for(unsigned r=0;r<rounds;++r){
        std::shuffle(order.begin(),order.end(),rng);
        for(unsigned i=0;i<order.size();++i){auto& method=methods[order[i]];auto seconds=measure(method);
            assert(!std::memcmp(data,saved,sizeof(data)));
            std::printf("%u,%u,%u,%s,%u,%.6f,%.9g\n",seed,r,i,method.name,method.loops,seconds*1.e9/method.loops,method.error);
        }
    }
    fftw_destroy_plan(plan);vDSP_destroy_fftsetupD(vd);
}
