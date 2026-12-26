#include "odd.hpp"
#include <arm_neon.h>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>
#include <utility>

namespace abfft::any {
namespace {
using V=float64x2_t;

// Good-Thomas. Input A*(s/A mod B)+B*j has (A,B) digits (j,s/A mod B)
// in the additive coordinates B*j+A*k mod AB. After the A-DFT,
// a frequency m with m mod A = r needs a B-DFT at m/A mod B
// on the unpermuted s-axis.
struct Stage {
    int n,len;
    alignas(128) double cosine[32],sine[32];
    std::vector<int> index;
    Stage(int n,int len,bool first):n(n),len(len),index(n){
        for(int i=0;i<len;++i){
            cosine[i]=__cospi(2.*i/len);sine[i]=__sinpi(2.*i/len);
        }
        if(first){
            int b=n/len;
            for(int s=0;s<b;++s)for(int j=0;j<len;++j)
                index[s*len+j]=(s*len*inverse(len,b)+b*j)%n;
        }else{
            int a=n/len;
            for(int r=0;r<a;++r)for(int q=0;q<len;++q)
                index[r*len+q]=((r*len*inverse(len,a)+q*a)%n);
        }
    }
    static int inverse(int x,int m){
        for(int i=1;i<m;++i)if((x*i)%m==1)return i;
        return 0;
    }
};

template<int D,class Read,class Write>
__attribute__((always_inline)) inline void codelet(const Stage& t,Read read,Write write){
    constexpr int h=D/2;
    V e[h],o[h];
    V x=read(0),dc=x;
    #pragma clang loop unroll(full)
    for(int j=0;j<h;++j){
        auto a=read(1+j),b=read(D-1-j);
        e[j]=a+b;
        auto z=a-b;
        o[j]=vextq_f64(z,z,1)*V{-1.,1.};
        dc+=e[j];
    }
    write(0,dc);
    #pragma clang loop unroll(full)
    for(int k=1;k<=h;++k){
        V c=x,s=o[0]*t.sine[k];
        c=vfmaq_n_f64(c,e[0],t.cosine[k]);
        #pragma clang loop unroll(full)
        for(int j=1;j<h;++j){
            int q=(k*(1+j))%D;
            c=vfmaq_n_f64(c,e[j],t.cosine[q]);
            s=vfmaq_n_f64(s,o[j],t.sine[q]);
        }
        write(k,c+s);
        write(D-k,c-s);
    }
}
using Step=void(*)(const Stage&,const double*,double*);
template<int D,bool First,bool Packed>
__attribute__((noinline)) void pass(const Stage& t,const double* x,double* y){
    int w=t.n/D;
    for(int j=0;j<w;++j){
        auto read=[&](int u){
            if constexpr(First){
                auto k=t.index[j*D+u];
                if constexpr(Packed)return vld1q_f64(x+2*k);
                else return V{x[k],x[t.n+k]};
            }else return vld1q_f64(x+2*(D*j+u));
        };
        auto write=[&](int u,V z){
            if constexpr(First)vst1q_f64(y+2*(j+w*u),z);
            else{
                int k=t.index[j*D+u];
                if constexpr(Packed)vst1q_f64(y+2*k,z);
                else{y[k]=z[0];y[t.n+k]=z[1];}
            }
        };
        codelet<D>(t,read,write);
    }
}
template<bool First>
Step get(int d,bool packed){
    switch(d){
#define ODD(D) case D:return packed?pass<D,First,true>:pass<D,First,false>
    ODD(3);ODD(5);ODD(7);ODD(9);ODD(11);ODD(13);ODD(15);
    ODD(17);ODD(19);ODD(21);ODD(23);ODD(25);ODD(27);ODD(29);ODD(31);
#undef ODD
    }
    return nullptr;
}
struct PFA final:Kernel{
    Stage first,last;
    Step one,two;
    std::vector<double> tmp;
    PFA(int a,int b,bool packed):first(a*b,a,true),last(a*b,b,false),
        one(get<true>(a,packed)),two(get<false>(b,packed)),tmp(a*b*2){}
    void run(const double* x,double* y)override{
        one(first,x,tmp.data());
        two(last,tmp.data(),y);
    }
    std::string label()const override{
        return "PFA-"+std::to_string(first.len)+"x"+std::to_string(last.len);
    }
};
std::vector<std::pair<int,int>> shapes(size_t n){
    std::vector<std::pair<int,int>> out;
    if(n%2==0||n>31*31)return out;
    for(int a=3;a<=31;a+=2){
        if(n%a)continue;
        int b=n/a;
        if(b>=3&&b<=31&&std::gcd(a,b)==1)out.emplace_back(a,b);
    }
    return out;
}
}
unsigned odd_modes(size_t n){return shapes(n).size();}
std::unique_ptr<Kernel> odd(size_t n,bool packed,unsigned mode){
    auto options=shapes(n);
    if(mode>=options.size())return nullptr;
    auto [a,b]=options[mode];
    return std::make_unique<PFA>(a,b,packed);
}
}
