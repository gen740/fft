// Compare every coordinate against the literal, ordered real-FMA wire list.
#include "exact.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <random>
#include <vector>
int main(){
    struct Gate {int a,b;double c;};
    std::vector<Gate> gates(22240);
    for(auto& g:gates)if(std::scanf("%d%d%la",&g.a,&g.b,&g.c)!=3)return 1;
    int out[2048];
    for(int& v:out)if(std::scanf("%d",&v)!=1)return 1;
    std::vector<double> value(2049+gates.size());
    auto read=[&](int a){return a>0?value[a]:-value[-a];};
    alignas(128) std::array<double,2048> x,y;
    std::mt19937_64 rng(63819);
    abfft::Exact1024 plan;
    double worst=0.;
    for(int i=0;i<2060;++i){
        if(i<2048){x.fill(0);x[i]=1;}
        else for(auto& d:x)d=std::uniform_real_distribution<double>(-1,1)(rng);
        for(int j=0;j<1024;++j){value[2*j+1]=x[j];value[2*j+2]=x[j+1024];}
        int dst=2049;
        for(auto g:gates)value[dst++]=std::fma(g.c,read(g.b),read(g.a));
        const auto before=x;
        y.fill(NAN);
        plan.transform(x.data(),x.data()+1024,y.data(),y.data()+1024);
        if(before!=x)return 2;
        for(int j=0;j<2048;++j){
            if(y[j]!=value[out[j]])return 3;
            if(i<2048){
                auto t=2.*((i*j)&1023)/1024+(i>=1024?.5:0.);
                auto exact=j<1024?__cospi(t):__sinpi(t);
                worst=std::max(worst,std::abs(y[j]-exact));
            }
        }
    }
    std::printf("2048 basis inputs and 12 random vectors agree with scalar FMA, ignoring zero sign. Max basis component error %.10g\n",worst);
    return worst>1e-13;
}
