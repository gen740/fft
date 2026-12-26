#include <Accelerate/Accelerate.h>
#include <fftw3.h>
#include <pthread.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <random>
#include <vector>
#include "../../cpu_stream.hpp"
#include "plan.hpp"

using namespace bridge65536;
using namespace std::chrono;
constexpr int N=65536;
struct alignas(128) Split { double r[N],i[N]; };
static Split src,dst,saved,ref;
struct Trial {
    const char *name;
    std::function<void()> fn;
    double setup_ms,relerr=0,sample=0;
    int reps=1;
};
static std::vector<Trial> tests;
static auto now(){return steady_clock::now();}
static double ns(steady_clock::time_point st){return duration<double,std::nano>(now()-st).count();}
template<class K>
void add(const char* name){
    auto st=now();
    std::shared_ptr<K> p(new K);
    tests.push_back({name,[p](){p->apply(src.r,src.i,dst.r,dst.i);},ns(st)*1.e-6});
}
struct Sample {
    int bin;
    double r,i;
};
static std::vector<Sample> samples;
[[maybe_unused]] static void direct() {
    samples.clear();
    // Exact binary phases fed to sinpi/cospi. Kahan summation is a
    // floating-point cross-check, independent of the FFT implementations.
    std::mt19937_64 rng(40161);
    for(int j=0;j<40;++j){
        constexpr int edge[]={0,1,7,1024,N/2,N-1};
        int k=j<6 ? edge[j] : int(rng()%(N-1));
        double sr=0,si=0,cr=0,ci=0;
        for(unsigned p=0;p<N;++p){
            double arg=2.0*((p*k)&(N-1))/N;
            double u=__cospi(arg),v=__sinpi(arg);
            double a=src.r[p]*u-src.i[p]*v-cr, b=src.i[p]*u+src.r[p]*v-ci;
            double tr=sr+a,ti=si+b;
            cr=(tr-sr)-a;ci=(ti-si)-b;sr=tr;si=ti;
        }
        samples.push_back({k,sr,si});
    }
}
void verify(Trial& t,int seed){
    std::memset(&dst,0xff,sizeof dst);
    t.fn();
    if(std::memcmp(&src,&saved,sizeof src)!=0)std::abort();
    double sum=0,norm=0;
    for(int k=0;k<N;++k){
        double x=dst.r[k]-ref.r[k],y=dst.i[k]-ref.i[k];
        sum+=x*x+y*y;
        norm+=ref.r[k]*ref.r[k]+ref.i[k]*ref.i[k];
    }
    if(!(sum<=1e-24*norm)){
        std::fprintf(stderr,"%d %s relerr=%.4g\n",seed,t.name,std::sqrt(sum/norm));std::abort();
    }
    t.relerr=std::max(t.relerr,std::sqrt(sum/norm));
    sum=norm=0;
    for(auto s:samples){
        double x=dst.r[s.bin]-s.r,y=dst.i[s.bin]-s.i;
        sum+=x*x+y*y;
        norm+=s.r*s.r+s.i*s.i;
    }
    if(!(sum<=1e-24*norm))std::abort();
    t.sample=std::max(t.sample,std::sqrt(sum/norm));
}

int main(int argc,char**argv){
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED,0);
    int rounds=std::atoi(argv[1]),ms=std::atoi(argv[2]);
    auto st=now();
    fftw_iodim dim{N,1,1};
    auto f=fftw_plan_guru_split_dft(1,&dim,0,nullptr,src.i,src.r,dst.i,dst.r,
#if defined(SURVEY)
                              FFTW_MEASURE |
#elif defined(FINAL)
                              FFTW_PATIENT |
#else
                              FFTW_ESTIMATE |
#endif
                              FFTW_PRESERVE_INPUT);
    if(!f)return 1;
    std::fprintf(stderr,"FFTW plan %.4f s\n",ns(st)*1e-9);
    tests.push_back({"FFTW",[f](){fftw_execute(f);},ns(st)*1e-6});
    st=now();
    auto vd=vDSP_create_fftsetupD(16,kFFTRadix2);
    if(!vd)return 2;
    DSPDoubleSplitComplex x{src.r,src.i},y{dst.r,dst.i};
    tests.push_back({"vDSP",[&](){vDSP_fft_zopD(vd,&x,1,&y,1,16,FFT_INVERSE);},ns(st)*1e-6});
    add<tile::Stream<16,32,16,8,16,4,4,true>>("Stream");
#include <variants.inc>
    std::puts("seed,round,slot,name,loops,ns,relerr,sample,setup_ms");
    for(int a=3;a<argc;++a){
        int seed=std::atoi(argv[a]);
        std::mt19937_64 rng(seed);
        for(auto& t:tests)t.sample=t.relerr=0;
        for(int input=0;input<2;++input){
            if(!input){
                src={};
                src.r[N-1]=1;
            } else for(int k=0;k<N;++k) {
                src.r[k]=std::uniform_real_distribution<double>(-1,1)(rng);
                src.i[k]=std::uniform_real_distribution<double>(-1,1)(rng);
            }
            saved=src;
#ifdef FINAL
            direct();
#endif
            fftw_execute(f);
            if(std::memcmp(&src,&saved,sizeof src)!=0)std::abort();
            ref=dst;
            for(auto& t:tests)verify(t,seed);
        }
        std::vector<int> order;
        int count=0;
        for(auto& t:tests){
            order.push_back(count++);
            t.fn();
            st=now();
            for(int k=0;k<4;++k)t.fn();
            t.reps=std::clamp(int(ms*4e6/ns(st)),2,2048);
        }
        for(int rd=0;rd<rounds;++rd){
            std::shuffle(order.begin(),order.end(),rng);
            int slot=0;
            for(auto idx:order){
                auto& t=tests[idx];
                t.fn();
                st=now();
                for(int k=0;k<t.reps;++k)t.fn();
                double elapsed=ns(st);
                std::printf("%d,%d,%d,%s,%d,%.3f,%.5g,%.5g,%.6f\n",seed,rd,slot++,t.name,t.reps,elapsed/t.reps,t.relerr,t.sample,t.setup_ms);
            }
            std::fflush(stdout);
        }
    }
    fftw_destroy_plan(f);
    vDSP_destroy_fftsetupD(vd);
}
