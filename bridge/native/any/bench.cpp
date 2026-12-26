#include "references.hpp"
#ifdef ABFFT_AVX
#include "x86_64/avx1024.hpp"
#endif
#ifdef ABFFT_EXACT
#include "../exact.hpp"
#endif
#ifndef ABFFT_NO_ODD
#include "odd_dev/odd.hpp"
#endif
#include <chrono>
#include <ctime>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <pthread.h>
#include <cstdlib>
using namespace bench;
using Clock=std::chrono::steady_clock;
static double elapsed(Clock::time_point t){
    return std::chrono::duration<double,std::nano>(Clock::now()-t).count();
}
#ifdef ABFFT_EXACT
struct Exact final:Kernel{
    static constexpr int n=1024;
    abfft::Exact1024 impl;
    Buffer work;
    explicit Exact(bool packed):work(packed?4*n:0){}
    void run(const double* x,double* y) override{
        if(work.empty()){impl.transform(x,x+n,y,y+n);return;}
        auto a=work.data(),b=a+2*n;
        for(int j=0;j<n;++j){a[j]=x[2*j];a[j+n]=x[2*j+1];}
        impl.transform(a,a+n,b,b+n);
        for(int j=0;j<n;++j){y[2*j]=b[j];y[2*j+1]=b[j+n];}
    }
    std::string label()const override{return "Exact1024";}
};
#endif
struct Method{
    std::string name;
    Plan plan;
    double setup;
    size_t loops=1;
    double error=0;
};
static double sample(Data& d,Kernel& plan,size_t count){
    auto start=Clock::now();
    for(size_t j=0;j<count;++j)plan.run(d.x,d.y);
    double ns=elapsed(start)/count;
    d.unchanged();
    return ns;
}
static size_t calibrate(Data& d,Kernel& plan,double ns){
    size_t k=1;
    double rate;
    do{
        rate=sample(d,plan,k);
        if(rate*k>=50000||k>=(1u<<20))break;
        k*=4;
    }while(true);
    return std::clamp<size_t>(std::ceil(ns/std::max(rate,1.)),1,1u<<26);
}
int main(int argc,char** argv){
    try{
        if(argc!=8&&argc!=14)throw std::invalid_argument("N packed planner rounds milliseconds seeds output-dir [(code label)x3]");
        const size_t n=std::stoull(argv[1]);
        bool packed=std::stoi(argv[2]);
        std::string planner=argv[3];
        int rounds=std::stoi(argv[4]),seeds=std::stoi(argv[6]);
        double target=std::stod(argv[5])*1.e6;
        if(rounds<1||seeds<1||!(target>0&&target<=1e10))throw std::invalid_argument("invalid measurement settings");
        const auto current=candidates(n,packed), legacy=candidates(n,packed,true);
        std::string dir=std::string(argv[7])+"/", id=std::to_string(n)+","+(packed?"interleaved,":"split,");
        auto file=[&](const char* name){
            std::ofstream stream;
            stream.exceptions(std::ios::failbit|std::ios::badbit);
            stream.open(dir+name,std::ios::app);
            stream<<std::setprecision(13);
            return stream;
        };
        auto raw=file("rows.csv"),plans=file("plans.csv");
#if defined(__APPLE__)
        if(pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0))throw std::runtime_error("QoS");
#endif
        Data d(n,packed);
        std::vector<Method> methods;
        auto add=[&](std::string name,auto create){
            auto t=Clock::now(); Plan plan=create();
            double setup=elapsed(t)*1e-6;
            if(plan)methods.push_back({name,std::move(plan),setup});
        };
        // Keep live plans bound to identical arrays. Start each FFTW planner with
        // no FFTW wisdom so a previous mode cannot supply a cached answer.
        const std::pair<std::string,unsigned> modes[]={
            {"estimate",FFTW_ESTIMATE},{"measure",FFTW_MEASURE},
            {"patient",FFTW_PATIENT},{"exhaustive",FFTW_EXHAUSTIVE}};
        for(auto& [mode,flags]:modes){
            if(planner!="all"&&planner!=mode)continue;
            fftw_forget_wisdom();
            add(planner=="all"?"fftw_"+mode:"fftw",[&]{
                return std::make_unique<FFTW>(n,packed,flags,d.x,d.y);
            });
        }
        if(methods.empty())throw std::invalid_argument("unknown FFTW planner");
#if defined(__APPLE__)
        bool pow=std::has_single_bit(n);
        if(pow&&n>=4&&n<=(1<<20))
            add("vdsp_fft",[&]()->Plan{auto p=std::make_unique<Accelerate>(n,packed,true);if(!p->radix)return {};return p;});
        auto odd=n>>std::countr_zero(n);
        if(n>=4&&(pow||((odd==3||odd==5||odd==15)&&n%8==0)))
            add("vdsp_dft",[&]()->Plan{auto p=std::make_unique<Accelerate>(n,packed,false);if(!p->dft)return {};return p;});
#endif
        Kernel& fftw=*methods[0].plan;
        d.input(fftw,23881);
        // Plans are fixed before timing. Archived codes are local to a menu,
        // so require the archived label to match the implementation as well.
        auto fixed=[&](std::string name,const std::vector<Recipe>& menu,int arg=0){
            const auto& recipe=menu.at(arg?std::stoul(argv[arg]):0);
            add(name,[&]{return make_plan(recipe);});
            const auto& m=methods.back();
            if(arg&&m.plan->label()!=argv[arg+1])
                throw std::invalid_argument("archived plan mismatch: "+name);
            plans<<id<<name<<','<<menu.size()<<",0,"<<recipe.code<<','<<m.plan->label()<<",0,"<<m.setup<<'\n';
        };
        if(argc==14){
            fixed("selected",current,8);
            fixed("dedicated",current,10);
            fixed("diamond",legacy,12);
        }else{
#ifdef ABFFT_AVX
            if(n==1024||n==65536){
                // This direct kernel has no menu index. Do not identify it
                // with mode zero, which must keep its historical meaning.
                add("selected",[&]{
                    auto kernel=tuned_x86(n,packed);
                    if(!kernel)throw std::logic_error("missing tuned x86 plan");
                    return kernel;
                });
                const auto& m=methods.back();
                plans<<id<<"selected,1,0,tuned_x86,"<<m.plan->label()<<",0,"<<m.setup<<'\n';
            }else
#endif
            fixed("selected",current);
            fixed("diamond",legacy);
        }
#ifdef ABFFT_EXACT
        if(n==1024)add("exact",[&]{return std::make_unique<Exact>(packed);});
#endif
#ifdef ABFFT_AVX
        if(n==1024)add("avx1024",[&]{return avx1024(packed);});
#endif
        unsigned first_non_crt=0, narrow_code=0;
        if(auto code=std::getenv("ABFFT_CONTROL_CODE")){
            const char* label=std::getenv("ABFFT_CONTROL_LABEL");
            if(!label)throw std::invalid_argument("missing two-lane control label");
            narrow_code=std::stoul(code);
            add("narrow",[&]{return narrow_plan(n,packed,narrow_code);});
            if(methods.back().plan->label()!=label)
                throw std::invalid_argument("two-lane control label mismatch");
        }
        if(n==1024||n==65536)add("previous",[&]{return narrow_plan(n,packed,0);});
#ifndef ABFFT_NO_ODD
        first_non_crt=odd_modes(n);
        if(first_non_crt)add("pre_crt",[&]{return make_plan(n,packed,false,first_non_crt);});
#endif
        for(auto& m:methods){
            if(m.name!="selected"&&m.name!="dedicated"&&m.name!="diamond")
                plans<<id<<m.name<<",1,0,"<<(m.name=="pre_crt"?std::to_string(first_non_crt):m.name=="narrow"?std::to_string(narrow_code):"0")<<","<<m.plan->label()<<",0,"<<m.setup<<'\n';
            d.check(*m.plan);
            m.loops=calibrate(d,*m.plan,target);
        }
#if defined(__linux__)
        auto load=file("cpu.csv");
        auto snapshot=[&](const char* tag){
            load<<id<<tag<<','<<sched_getcpu()<<','<<std::time(nullptr)<<'\n';
        };
        snapshot("start");
#endif
        std::vector<int> order(methods.size());
        std::iota(order.begin(),order.end(),0);
        for(int s=0;s<seeds;++s){
            const char* base=std::getenv("FFT_SEED");
            unsigned seed=(base?std::stoul(base):536311u)+97u*s;
            d.input(fftw,seed);
            double err=d.direct();
            std::mt19937_64 gen(seed^n);
            for(auto& m:methods)m.error=d.check(*m.plan);
            for(int r=0;r<rounds;++r){
                std::shuffle(order.begin(),order.end(),gen);
                int slot=0;
                for(auto index:order){
                    auto& m=methods[index];
                    m.plan->run(d.x,d.y);
                    double ns=sample(d,*m.plan,m.loops);
                    raw<<id<<seed<<','<<r<<','<<slot++<<','<<m.name<<','<<m.loops<<','<<ns<<','<<m.error<<','<<err<<'\n';
                }
            }
        }
#if defined(__linux__)
        snapshot("end");
#endif
        std::cerr<<id<<fftw_version<<"\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
