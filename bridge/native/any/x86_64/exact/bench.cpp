// Linux AVX2 + FMA3, one input transform per call. See run.py for the build.
#include "../../references.hpp"
#include "../avx1024.hpp"
#include "../../../exact.hpp"
#include "exact_avx.hpp"
#include <array>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sched.h>
using namespace bench;
using Clock = std::chrono::steady_clock;
constexpr int N = 1024;
constexpr int width = 2*N;

struct Exact final : Kernel {
    abfft::Exact1024 plan;
    Buffer work;
    explicit Exact(bool packed):work(packed?4*N:0){}
    void run(const double* x,double* y) override {
        if(work.empty()){plan.transform(x,x+N,y,y+N);return;}
        auto a=work.data(), b=a+width;
        for(int j=0;j<N;++j){a[j]=x[2*j];a[j+N]=x[2*j+1];}
        plan.transform(a,a+N,b,b+N);
        for(int j=0;j<N;++j){y[2*j]=b[j];y[2*j+1]=b[j+N];}
    }
    std::string label() const override{return "Exact1024";}
};
struct Wide final : Kernel {
    bool packed;
    explicit Wide(bool p):packed(p){}
    void run(const double* x,double* y) override {
        abfft::ExactAVX1024::transform(x,y,packed);
    }
    std::string label() const override{return "ExactAVX1024";}
};

// Wire numbering is independent of the generated instruction order and data layout.
static void check(){
    struct Gate{int a,b; double c;};
    std::vector<Gate> gates(22240);
    int dst=width+1;
    for(auto& g:gates){
        if(std::scanf("%d%d%la",&g.a,&g.b,&g.c)!=3 || !g.a || !g.b ||
           std::abs(g.a)>=dst || std::abs(g.b)>=dst || !std::isfinite(g.c))
            throw std::runtime_error("bad gate");
        ++dst;
    }
    std::array<int,width> out;
    for(auto& w:out)
        if(std::scanf("%d",&w)!=1 || w<=width || w>=dst) throw std::runtime_error("bad output");
    std::vector<double> v(dst);
    auto read=[&](int w){return w>0?v[w]:-v[-w];};
    for(bool packed:{false,true}){
        Data d(N,packed);
        Exact prior(packed);
        Wide next(packed);
        std::mt19937_64 gen(8016901);
        auto slot=[&](int k){return packed?2*(k%N)+k/N:k;};
        double worst=0;
        for(int t=0;t<width+12;++t){
            for(int j=0;j<width;++j){
                double x=t<width?double(j==t):std::uniform_real_distribution<double>(-1,1)(gen);
                d.saved[slot(j)]=x;
                v[1+2*(j%N)+j/N]=x;
            }
            std::copy(d.saved.begin(),d.saved.end(),d.x);
            int w=width+1;
            for(auto g:gates)v[w++]=std::fma(g.c,read(g.b),read(g.a));
            for(Kernel* p:std::array<Kernel*,2>{&prior,&next}){
                std::fill_n(d.y,width,NAN);
                p->run(d.x,d.y);
                d.unchanged();
                for(int j=0;j<width;++j)
                    if(!std::isfinite(d.y[slot(j)]) || d.y[slot(j)]!=v[out[j]])
                        throw std::runtime_error(p->label()+" disagrees with scalar FMA at input "+
                                                 std::to_string(t)+" component "+std::to_string(j));
            }
            if(t<width)for(int j=0;j<width;++j){
                int phase=(t*j+(t>=N?N/4:0))%N;
                long double a=(2*std::numbers::pi_v<long double>/N)*phase;
                double ref=j<N?std::cos(a):std::sin(a);
                worst=std::max(worst,std::abs(d.y[slot(j)]-ref));
            }
        }
        if(!(worst<1e-13))throw std::runtime_error("basis error");
        std::cout<<(packed?"interleaved":"split")<<",2048,12,22240,"<<std::setprecision(17)<<worst<<"\n";
    }
}
static double ns(Clock::time_point start){
    return std::chrono::duration<double,std::nano>(Clock::now()-start).count();
}
static double sample(Data& d,Kernel& p,int loops){
    auto start=Clock::now();
    for(int i=0;i<loops;++i)p.run(d.x,d.y);
    auto elapsed=ns(start);
    d.unchanged();
    return elapsed/loops;
}
static void timing(bool packed,unsigned base,const std::string& dir){
    Data d(N,packed);
    std::string layout=packed?"interleaved":"split";
    struct Method {std::string name; Plan p; int loops=1; double error=0;};
    std::vector<Method> group;
    std::ofstream raw,setup,log;
    auto open=[&](auto& f,const char* path){
        f.exceptions(std::ios::failbit|std::ios::badbit);
        f.open(dir+"/"+path,std::ios::app);
        f<<std::setprecision(17);
    };
    open(raw,"rows.csv");open(setup,"plans.csv");open(log,"fftw.txt");
    auto add=[&](std::string name,auto create){
        auto start=Clock::now();
        Plan p=create();
        double ms=ns(start)/1e6;
        setup<<layout<<','<<name<<','<<p->label()<<','<<ms<<'\n';
        group.push_back({name,std::move(p)});
    };
    const std::pair<const char*,unsigned> modes[]={
        {"estimate",FFTW_ESTIMATE},{"measure",FFTW_MEASURE},
        {"patient",FFTW_PATIENT},{"exhaustive",FFTW_EXHAUSTIVE}};
    for(auto [name,flags]:modes){
        fftw_forget_wisdom();
        add(name,[&]{return std::make_unique<FFTW>(N,packed,flags,d.x,d.y);});
        char* desc=fftw_sprint_plan(static_cast<FFTW&>(*group.back().p).plan);
        if(!desc)throw std::runtime_error("missing FFTW plan");
        log<<fftw_version<<" "<<layout<<" "<<name<<"\n"<<desc<<"\n";fftw_free(desc);
    }
    add("exact",[&]{return std::make_unique<Exact>(packed);});
    add("avx",[&]{return std::make_unique<Wide>(packed);});
    add("flat",[&]{return tuned_x86(N,packed);});
    auto& ref=*group.front().p;
    d.input(ref,23881);
    for(auto& m:group){
        d.check(*m.p);
        for(int k=1;;k*=4){
            double rate=sample(d,*m.p,k);
            if(k*rate>=50000 || k>=1048576){
                m.loops=int(std::clamp(std::ceil(3e6/std::max(1.,rate)),1.,1.e6));
                break;
            }
        }
    }
    std::array<int,7> order;
    std::iota(order.begin(),order.end(),0);
    for(unsigned s=0;s<3;++s){
        unsigned seed=base+97*s;
        d.input(ref,seed);
        double err=d.direct();
        for(auto& m:group)m.error=d.check(*m.p);
        std::mt19937_64 gen(seed^N);
        for(int r=0;r<9;++r){
            std::shuffle(order.begin(),order.end(),gen);
            int slot=0;
            for(int idx:order){
                auto& m=group[idx];
                m.p->run(d.x,d.y);
                int cpu=sched_getcpu();
                double dt=sample(d,*m.p,m.loops);
                int end=sched_getcpu();
                raw<<layout<<','<<seed<<','<<r<<','<<slot++<<','<<m.name<<','<<m.loops
                   <<','<<dt<<','<<m.error<<','<<err<<','<<cpu<<','<<end<<'\n';
            }
        }
    }
}
int main(int argc,char** argv){
    try{
        if(argc==2 && std::string(argv[1])=="check")check();
        else if(argc==4)timing(std::stoi(argv[1]),std::stoul(argv[2]),argv[3]);
        else throw std::invalid_argument("use run.py");
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
