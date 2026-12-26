#include "pair.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

namespace {
constexpr int n=1024;
struct Gate { int x,y; double c; };
using Data=std::array<double,4*n>;
}

int main() {
    std::vector<Gate> gates(22240);
    std::vector<int> out(2*n);
    for (auto& g : gates)
        if (std::scanf("%d %d %la",&g.x,&g.y,&g.c)!=3) return 1;
    for (auto& w : out)
        if (std::scanf("%d",&w)!=1) return 1;
    std::mt19937_64 rng(32077);
    alignas(128) Data src{}, dst{};
    std::vector<double> v(2*n+gates.size()+1);
    auto wire=[&](int j){return j>0?v[j]:-v[-j];};
    double worst=0;
    for(int trial=0;trial<2*n+12;++trial){
        src.fill(0);
        if(trial<2*n){
            src[2*trial]=1;
            src[2*(2*n-1-trial)+1]=1;
        }else{
            for(auto& x:src)x=std::uniform_real_distribution<double>(-1,1)(rng);
        }
        auto before=src;
        dst.fill(NAN);
        abfft::Pair1024::transform(src.data(),dst.data());
        assert(before==src);
        for(int l=0;l<2;++l){
            for(int k=0;k<n;++k){
                v[2*k+1]=src[2*k+l];
                v[2*k+2]=src[2*(n+k)+l];
            }
            int j=2*n+1;
            for(auto g:gates)v[j++]=std::fma(g.c,wire(g.y),wire(g.x));
            for(int k=0;k<2*n;++k){
                const auto y=dst[2*k+l];
                if(y!=v[out[k]]){
                    std::fprintf(stderr,"SLP mismatch trial=%d lane=%d component=%d\n",trial,l,k);
                    return 2;
                }
                if(trial>=2*n)continue;
                int sample=l?2*n-1-trial:trial;
                double t=2.*((sample*k)&(n-1))/n;
                if(sample>=n)t+=.5;
                double ref=k<n?__cospi(t):__sinpi(t);
                worst=std::max(worst,std::abs(y-ref));
            }
        }
    }
    std::printf("All 2048 real-coordinate bases per lane + 12 random pairs match scalar FMA "
                "(zero signs ignored). Maximum basis error %.9g\n",worst);
    return worst<1.e-13?0:3;
}
