#pragma once
#include <array>
#include <arm_neon.h>
#include <cmath>
#include <utility>
#include <type_traits>

// 1024-point positive-exponent complex FFT, separate real/imaginary input/output.
// Tiled Cooley-Tukey with bridge-derived codelets. ARM64 macOS, double precision.
namespace tiled {
using V=float64x2_t;
struct Z{V r,i;};
template<int N> using A=std::array<Z,N>;
#include "kernels.hpp"

inline Z add(Z a,Z b){return {a.r+b.r,a.i+b.i};}
inline Z sub(Z a,Z b){return {a.r-b.r,a.i-b.i};}
inline Z low(Z a,Z b){return {vzip1q_f64(a.r,b.r),vzip1q_f64(a.i,b.i)};}
inline Z high(Z a,Z b){return {vzip2q_f64(a.r,b.r),vzip2q_f64(a.i,b.i)};}
inline Z load(const double* r,const double* i,int off){return {vld1q_f64(r+off),vld1q_f64(i+off)};}
inline void store(double* r,double* i,int off,Z z){vst1q_f64(r+off,z.r);vst1q_f64(i+off,z.i);}
inline Z rotate(Z z,Z c){
    return {vfmsq_f64(z.r*c.r,z.i,c.i),vfmaq_f64(z.i*c.r,z.r,c.i)};
}
template<int K,int N> __attribute__((always_inline)) inline Z local_phase(Z x){
    constexpr double t=.7071067811865475244;
    if constexpr(K==0)return x;
    else if constexpr(K>=N/4){auto y=local_phase<K-N/4,N>(x);return {-y.i,y.r};}
    else if constexpr(K==N/8)return {(x.r-x.i)*t,(x.r+x.i)*t};
    else {
        constexpr double c[]={1,.980785280403230449,.923879532511286756,.831469612302545237,
                             t,.555570233019602225,.382683432365089772,.195090322016128268,0};
        constexpr int j=(32/N)*K;
        return rotate(x,{vdupq_n_f64(c[j]),vdupq_n_f64(c[8-j])});
    }
}
template<int N,int S=1,class Read>
__attribute__((always_inline)) inline A<N> plain(const Read& read,int j=0){
    if constexpr(N==4){
        auto a=read(j),b=read(j+S),c=read(j+2*S),d=read(j+3*S);
        auto p=add(a,c),q=add(b,d),u=sub(a,c),v=sub(b,d);
        return {add(p,q),Z{u.r-v.i,u.i+v.r},sub(p,q),Z{u.r+v.i,u.i-v.r}};
    }else if constexpr(N==8){
        auto a=plain<4,2*S>(read,j),b=plain<4,2*S>(read,j+S);
        A<8> y;
        [&]<size_t... K>(std::index_sequence<K...>){
            ((b[K]=local_phase<K,8>(b[K]),y[K]=add(a[K],b[K]),y[K+4]=sub(a[K],b[K])),...);
        }(std::make_index_sequence<4>());
        return y;
    }else{
        auto a=plain<N/2,2*S>(read,j);
        auto b=plain<N/4,4*S>(read,j+S),c=plain<N/4,4*S>(read,j+3*S);
        A<N> y;
        auto lane=[&]<int K>(){
            auto t=local_phase<K,N>(b[K]),u=local_phase<3*K,N>(c[K]);
            auto p=add(t,u),q=sub(t,u),h=a[K+N/4];
            y[K]=add(a[K],p);y[K+N/2]=sub(a[K],p);
            y[K+N/4]={h.r-q.i,h.i+q.r};y[K+3*N/4]={h.r+q.i,h.i-q.r};
        };
        [&]<size_t... K>(std::index_sequence<K...>){(lane.template operator()<K>(),...);}(std::make_index_sequence<N/4>());
        return y;
    }
}
template<int N,int Use,class Read> __attribute__((always_inline)) inline A<N> local(const Read& read){
    if constexpr(Use==1)return bridge<N>(read);
    else return plain<N>(read);
}

template<int P,int Q,int R,int First,int Middle,int Last,int Layout=0,int MidMode=0,int EndMode=0>
struct Plan{
    static_assert(P*Q*R==1024);
    static constexpr int H=R/2, K=Q*H;
    static constexpr int phase_at(int q,int s){return Layout&1?s*Q+q:q*H+s;}
    static constexpr int outer_at(int p,int k){return Layout&2?k*P+p:p*K+k;}
    static constexpr int temp_at(int q,int s){return Layout&4?s*Q+q:q*H+s;}
    static constexpr int split_at(int p,int k){return Layout&8?k*P+p:p*K+k;}
    static_assert(MidMode!=4 || (Middle==1 && Q==8));
    static_assert(EndMode!=4 || (Last==1 && P==8));
    alignas(128) std::conditional_t<MidMode==4,Coeff8[H],Z[Q*H]> phase;
    alignas(128) std::conditional_t<EndMode==4,Coeff8[K],Z[P*K]> outer;
    template<int Mode,int D> static __attribute__((always_inline)) inline Z phase_apply(Z v,Z c,int p){
        if constexpr(Mode==0)return rotate(v,c);
        if constexpr(Mode==3)if(p>=D/2)return rotate(v,c);
        auto a=vfmsq_f64(v.r,v.i,c.r);
        auto b=vfmaq_f64(v.i,a,c.i);
        return {vfmsq_f64(a,b,c.r),b};
    }
    template<int Mode,int D> static Z table(int p,int k,int n){
        if constexpr(Mode==2)if(k>=n/(2*D))k-=n/D;
        auto c=coefficient(p,k,n);
        if constexpr(Mode==0)return c;
        if constexpr(Mode==3)if(p>=D/2)return c;
        double u=1.*p*k/n,v=1.*p*(k+1)/n;
        return {{__sinpi(u)/__cospi(u),__sinpi(v)/__cospi(v)},c.i};
    }
    Plan(){
        if constexpr(MidMode==4){
            for(int s=0;s<H;s++)phase[s]=factors8([&](int q){return coefficient(q,2*s,Q*R);});
        }else for(int q=1;q<Q;q++)for(int s=0;s<H;s++)phase[phase_at(q,s)]=table<MidMode,Q>(q,2*s,Q*R);
        if constexpr(EndMode==4){
            for(int k=0;k<K;k++)outer[k]=factors8([&](int p){return coefficient(p,2*k,1024);});
        }else for(int p=1;p<P;p++)for(int k=0;k<K;k++)outer[outer_at(p,k)]=table<EndMode,P>(p,2*k,1024);
    }
    static Z coefficient(int p,int k,int n){
        double u=2.*p*k/n,v=2.*p*(k+1)/n;
        return {{__cospi(u),__cospi(v)},{__sinpi(u),__sinpi(v)}};
    }
    __attribute__((noinline)) void transform(const double* __restrict r,const double* __restrict i,
                                           double* __restrict ro,double* __restrict io) const {
        alignas(128) Z S[P*K];
        for(int p=0;p<P;p+=2){
            alignas(128) Z tmp[2][Q*H];
            for(int q=0;q<Q;q++){
                auto y=local<R,First>([&](int j){return load(r,i,p+P*(q+Q*j));});
                #pragma clang loop unroll(full)
                for(int s=0;s<H;s++){
                    tmp[0][temp_at(q,s)]=low(y[2*s],y[2*s+1]);
                    tmp[1][temp_at(q,s)]=high(y[2*s],y[2*s+1]);
                }
            }
            for(int l=0;l<2;l++){
              auto stage=[&]<int Shift>() __attribute__((always_inline)){
                for(int s=Shift*H/2;s<(MidMode==2?(Shift+1)*H/2:H);s++){
                A<Q> y;
                if constexpr(MidMode==4)y=scaled8([&](int q){return tmp[l][temp_at(q,s)];},phase[s]);
                else y=local<Q,Middle>([&](int q){
                    auto v=tmp[l][temp_at(q,s)];
                    return q==0?v:phase_apply<MidMode,Q>(v,phase[phase_at(q,s)],q);
                });
                #pragma clang loop unroll(full)
                for(int t=0;t<Q;t++)S[split_at(p+l,H*t+s)]=y[(t+Shift)%Q];
                }
              };
              stage.template operator()<0>();
              if constexpr(MidMode==2)stage.template operator()<1>();
            }
        }
        auto final=[&]<int Shift>() __attribute__((always_inline)){
          for(int k=Shift*K/2;k<(EndMode==2?(Shift+1)*K/2:K);k++){
            A<P> y;
            if constexpr(EndMode==4)y=scaled8([&](int p){return S[split_at(p,k)];},outer[k]);
            else y=local<P,Last>([&](int p){
                auto v=S[split_at(p,k)];
                return p==0?v:phase_apply<EndMode,P>(v,outer[outer_at(p,k)],p);
            });
            #pragma clang loop unroll(full)
            for(int j=0;j<P;j++)store(ro,io,2*(K*j+k),y[(j+Shift)%P]);
          }
        };
        final.template operator()<0>();
        if constexpr(EndMode==2)final.template operator()<1>();
    }
};
}

namespace tiled {
using Fast1024 = Plan<8,8,16,0,1,1,15,4,4>;
using AllBridge1024 = Plan<8,8,16,1,1,1,15,4,4>;
}
