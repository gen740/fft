// Positive, unnormalized, out of place, both transforms measured together.
#include <Accelerate/Accelerate.h>
#include <fftw3.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <numeric>
#include <pthread.h>
#include <random>
#include <vector>
#include "variants.hpp"

using Clock=std::chrono::steady_clock;
constexpr int m=10,n=1<<m;
using Data=std::array<double,4*n>;
struct Entry {
    const char* name;
    std::function<void()> run;
    double setup_ms=0, error=0;
    int loops=1;
};

double seconds(Clock::time_point begin){
    return std::chrono::duration<double>(Clock::now()-begin).count();
}

// Batch lanes adjacent <-> two conventional, contiguous transforms.
void separate(const double* src,double* lanes,bool split){
    for(int k=0;k<n;k+=2){
        auto r=vld2q_f64(src+2*k);
        auto i=vld2q_f64(src+2*(n+k));
        for(int j=0;j<2;++j){
            auto p=lanes+2*j*n;
            if(split){
                vst1q_f64(p+k,r.val[j]);
                vst1q_f64(p+n+k,i.val[j]);
            }else{
                const float64x2x2_t pair{{r.val[j],i.val[j]}}; vst2q_f64(p+2*k,pair);
            }
        }
    }
}

void combine(const double* lanes,double* dst,bool split){
    for(int k=0;k<n;k+=2){
        float64x2x2_t r{},i{};
        for(int j=0;j<2;++j){
            auto p=lanes+2*j*n;
            if(split){
                r.val[j]=vld1q_f64(p+k);
                i.val[j]=vld1q_f64(p+n+k);
            }else{
                auto pair=vld2q_f64(p+2*k);
                r.val[j]=pair.val[0];
                i.val[j]=pair.val[1];
            }
        }
        vst2q_f64(dst+2*k,r);
        vst2q_f64(dst+2*(n+k),i);
    }
}

int main(int argc,char** argv){
    if(argc!=4)return 1;
    if(pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0))return 2;
    const unsigned seed=std::strtoul(argv[1],nullptr,10);
    const int rounds=std::atoi(argv[2]);
    const double target=std::atof(argv[3])*1.e-3;
    assert(rounds>0 && target>0.);
    alignas(128) Data src{},dst{},ref{},split_in{},split_out{},aos_in{},aos_out{};
    auto x=src.data(),y=dst.data();
    std::vector<Entry> methods;
    for(auto v:variants)
        methods.push_back({v.name,[=]{v.code(x,y);}});

    auto t=Clock::now();
    auto vd=vDSP_create_fftsetupD(m,kFFTRadix2);
    assert(vd);
    methods.push_back({"vdsp_pair",[=]{
        DSPDoubleSplitComplex a{x,x+2*n},b{y,y+2*n};
        vDSP_fftm_zopD(vd,&a,2,1,&b,2,1,m,2,FFT_INVERSE);
    },seconds(t)*1000});
    constexpr unsigned flags=FFTW_PATIENT|FFTW_PRESERVE_INPUT;
    t=Clock::now();
    fftw_iodim dim{n,2,2},batch{2,1,1};
    auto plan=fftw_plan_guru_split_dft(1,&dim,1,&batch,x+2*n,x,y+2*n,y,flags);
    assert(plan);
    methods.push_back({"fftw_pair",[=]{fftw_execute(plan);},seconds(t)*1000});
    auto as_complex=[](double* p){return reinterpret_cast<fftw_complex*>(p);};
    fftw_iodim contiguous{n,1,1};
    t=Clock::now();
    auto a=split_in.data(),b=split_out.data();
    auto s=fftw_plan_guru_split_dft(1,&contiguous,0,nullptr,a+n,a,b+n,b,flags);
    assert(s);
    double split_prep=seconds(t)*1000;
    auto split=[=]{
        fftw_execute(s);
        fftw_execute_split_dft(s,a+3*n,a+2*n,b+3*n,b+2*n);
    };
    methods.push_back({"fftw_two_split",[=]{
        separate(x,a,true);
        split();
        combine(b,y,true);
    },split_prep});
    t=Clock::now();
    auto u=aos_in.data(),v=aos_out.data();
    auto z=fftw_plan_dft_1d(n,as_complex(u),as_complex(v),FFTW_BACKWARD,flags);
    assert(z);
    double aos_prep=seconds(t)*1000;
    auto aos=[=]{
        fftw_execute(z);
        fftw_execute_dft(z,as_complex(u+2*n),as_complex(v+2*n));
    };
    methods.push_back({"fftw_two_aos",[=]{
        separate(x,u,false);
        aos();
        combine(v,y,false);
    },aos_prep});
    // Favorable controls. The two transforms are pre-separated before timing.
    methods.push_back({"fftw_pre_split",split,split_prep});
    methods.push_back({"fftw_pre_aos",aos,aos_prep});
    std::mt19937_64 rng(seed);
    for(auto& value:src)value=std::uniform_real_distribution<double>(-1,1)(rng);
    auto saved=src;
    separate(x,a,true);
    separate(x,u,false);
    auto saved_split=split_in,saved_aos=aos_in;
    for(int j=0;j<2;++j)for(int k=0;k<n;++k){
        double re=0,im=0;
        for(int i=0;i<n;++i){
            const double angle=2.*((i*k)&(n-1))/n;
            double c=__cospi(angle),d=__sinpi(angle);
            re+=x[2*i+j]*c-x[2*(n+i)+j]*d;
            im+=x[2*i+j]*d+x[2*(n+i)+j]*c;
        }
        ref[2*k+j]=re;
        ref[2*(k+n)+j]=im;
    }
    const double norm=std::inner_product(ref.begin(),ref.end(),ref.begin(),0.);
    auto measure=[](Entry& e){
        auto begin=Clock::now();
        for(int i=0;i<e.loops;++i)e.run();
        return seconds(begin);
    };
    for(auto& e:methods){
        dst.fill(NAN);
        split_out.fill(NAN);
        aos_out.fill(NAN);
        e.run();
        if(&e==&methods[methods.size()-2])combine(b,y,true);
        if(&e==&methods.back())combine(v,y,false);
        double err=0;
        for(int i=0;i<4*n;i++)err+=std::pow(ref[i]-dst[i],2);
        e.error=std::sqrt(err/norm);
        if(!(e.error<1.e-13)){
            std::fprintf(stderr,"DFT mismatch %s %.9g\n",e.name,e.error);
            return 3;
        }
        while(measure(e)<target*.5)e.loops*=2;
        e.loops*=2;
        assert(saved==src && split_in==saved_split && aos_in==saved_aos);
    }
    std::vector<unsigned> order(methods.size());
    std::iota(order.begin(),order.end(),0);
    for(int r=0;r<rounds;++r){
        std::shuffle(order.begin(),order.end(),rng);
        for(unsigned slot=0;slot<order.size();++slot){
            auto& e=methods[order[slot]];
            auto elapsed=measure(e);
            assert(saved==src && split_in==saved_split && aos_in==saved_aos);
            std::printf("%u,%d,%u,%s,%d,%.6f,%.9g,%.9g\n",seed,r,slot,e.name,
                        e.loops,elapsed*.5e9/e.loops,e.error,e.setup_ms);
        }
    }
    fftw_destroy_plan(plan);
    fftw_destroy_plan(s);
    fftw_destroy_plan(z);
    vDSP_destroy_fftsetupD(vd);
}
