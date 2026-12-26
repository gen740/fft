#pragma once
#include "plan.hpp"
#if defined(__APPLE__)
#include <Accelerate/Accelerate.h>
#else
#include <numbers>
#endif
#include <fftw3.h>
#include <algorithm>
#include <bit>
#include <cmath>
#include <random>
#include <stdexcept>
#include <cstring>
#include <limits>

namespace bench {
using namespace abfft::any;
using Plan=std::unique_ptr<Kernel>;
using Buffer=std::vector<double>;
struct Aligned {
    double* p=nullptr;
    explicit Aligned(size_t n){
        void* ptr;
        if(posix_memalign(&ptr,128,2*n*sizeof(double)))throw std::bad_alloc();
        p=static_cast<double*>(ptr);
        std::fill_n(p,2*n,0.);
    }
    Aligned(const Aligned&)=delete;
    ~Aligned(){free(p);}
};
struct FFTW final:Kernel{
    fftw_plan plan;
    FFTW(int n,bool packed,unsigned flags,double* x,double* y){
        flags|=FFTW_PRESERVE_INPUT;
        fftw_iodim dim{n,1,1};
        plan=packed?fftw_plan_dft_1d(n,reinterpret_cast<fftw_complex*>(x),
                        reinterpret_cast<fftw_complex*>(y),FFTW_BACKWARD,flags)
                   :fftw_plan_guru_split_dft(1,&dim,0,nullptr,x+n,x,y+n,y,flags);
        if(!plan)throw std::runtime_error("FFTW planning failed");
    }
    ~FFTW(){fftw_destroy_plan(plan);}
    // Uses the buffers bound at planning time.
    void run(const double*,double*)override{fftw_execute(plan);}
    std::string label()const override{return "FFTW";}
};
#if defined(__APPLE__)
struct Accelerate final:Kernel{
    size_t n;
    bool packed;
    FFTSetupD radix=nullptr;
    vDSP_DFT_SetupD dft=nullptr;
    Buffer tmp;
    Accelerate(size_t n,bool packed,bool pow):n(n),packed(packed),tmp(packed?4*n:0){
        if(pow)radix=vDSP_create_fftsetupD(std::countr_zero(n),kFFTRadix2);
        else dft=vDSP_DFT_zop_CreateSetupD(nullptr,n,vDSP_DFT_INVERSE);
    }
    ~Accelerate(){
        if(radix)vDSP_destroy_fftsetupD(radix);
        if(dft)vDSP_DFT_DestroySetupD(dft);
    }
    void run(const double* x,double* y)override{
        auto a=packed?tmp.data():const_cast<double*>(x),b=packed?tmp.data()+2*n:y;
        if(packed)for(size_t j=0;j<n;++j){a[j]=x[2*j];a[j+n]=x[2*j+1];}
        if(radix){
            DSPDoubleSplitComplex X{a,a+n},Y{b,b+n};
            vDSP_fft_zopD(radix,&X,1,&Y,1,std::countr_zero(n),FFT_INVERSE);
        }else vDSP_DFT_ExecuteD(dft,a,a+n,b,b+n);
        if(packed)for(size_t j=0;j<n;++j){y[2*j]=b[j];y[2*j+1]=b[j+n];}
    }
    std::string label()const override{return radix?"vDSP_fft":"vDSP_DFT";}
};
#endif
struct Data {
    size_t n;
    bool packed;
    Aligned in,out;
    double *x,*y;
    Buffer saved,ref;
    Data(size_t n,bool packed):n(n),packed(packed),in(n),out(n),x(in.p),y(out.p),saved(2*n),ref(2*n){}
    void input(Kernel& fftw,uint64_t seed,bool impulse=false){
        std::mt19937_64 gen(seed);
        for(auto& z:saved)z=impulse?0:std::uniform_real_distribution<double>(-1.,1.)(gen);
        if(impulse)saved[packed?2*(n-1):n-1]=1;
        std::copy(saved.begin(),saved.end(),x);
        fftw.run(x,y);
        std::copy_n(y,2*n,ref.begin());
        unchanged();
    }
    void unchanged()const{
        if(std::memcmp(x,saved.data(),2*n*sizeof(double)))throw std::runtime_error("modified input");
    }
    // Independent compensated DFT, with integer phase reduction before trig.
    double direct()const{
        const size_t count=n<=1024?n:32;
        double e=0,b=0;
        for(size_t t=0;t<count;++t){
            const size_t k=count==1?0:(n-1)*t/(count-1);
            double r=0,i=0,cr=0,ci=0;
            auto accumulate=[](double& s,double& c,double z){
                double h=z-c,u=s+h;
                c=(u-s)-h;s=u;
            };
            for(size_t j=0;j<n;++j){
#if defined(__APPLE__)
                double p=2.*(j*k%n)/n,c=__cospi(p),s=__sinpi(p);
#else
                const long double theta=2*std::numbers::pi_v<long double>*(j*k%n)/n;
                const double c=std::cos(theta),s=std::sin(theta);
#endif
                auto a=x[packed?2*j:j],d=x[packed?2*j+1:n+j];
                accumulate(r,cr,a*c-d*s);
                accumulate(i,ci,a*s+d*c);
            }
            auto dr=r-ref[packed?2*k:k],di=i-ref[packed?2*k+1:n+k];
            e+=dr*dr+di*di;b+=r*r+i*i;
        }
        auto rel=std::sqrt(e/b);
        if(!(rel<1e-10))throw std::runtime_error("FFTW vs direct DFT discrepancy");
        return rel;
    }
    double check(Kernel& impl){
        std::fill_n(y,2*n,std::numeric_limits<double>::quiet_NaN());
        impl.run(x,y);unchanged();
        double e=0,b=0;
        for(size_t j=0;j<2*n;++j){
            auto d=y[j]-ref[j];
            e+=d*d;b+=ref[j]*ref[j];
        }
        double rel=std::sqrt(e/b);
        if(!(rel<1e-10))throw std::runtime_error("output mismatch: "+impl.label()+" n="+std::to_string(n)+" rel*1e12="+std::to_string(rel*1e12));
        return rel;
    }
};
}
