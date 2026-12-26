#pragma once
#include <arm_neon.h>
#include <array>
#include <cmath>
#include <utility>

// Throughput-oriented comparison for 1024 points, independent of the
// low-count split-radix circuits. Explicit FMA only in the rotations.
namespace tile {
using V = float64x2_t;
struct Z { V r,i; };
template<int N> using A = std::array<Z,N>;

inline Z plus(Z a,Z b) { return {a.r+b.r,a.i+b.i}; }
inline Z minus(Z a,Z b) { return {a.r-b.r,a.i-b.i}; }
inline Z mul(Z a,Z b) {
    return {vfmsq_f64(a.r*b.r,a.i,b.i),vfmaq_f64(a.i*b.r,a.r,b.i)};
}
inline Z load(const double *r,const double *i,int pos) {
    return {vld1q_f64(r+pos),vld1q_f64(i+pos)};
}
inline void store(double *r,double *i,int pos,Z z) {
    vst1q_f64(r+pos,z.r);
    vst1q_f64(i+pos,z.i);
}
inline Z low(Z a,Z b) { return {vzip1q_f64(a.r,b.r),vzip1q_f64(a.i,b.i)}; }
inline Z high(Z a,Z b) { return {vzip2q_f64(a.r,b.r),vzip2q_f64(a.i,b.i)}; }
inline A<4> f4(Z a,Z b,Z c,Z d) {
    Z x=plus(a,c), y=plus(b,d), p=minus(a,c), q=minus(b,d);
    return {plus(x,y),{{p.r-q.i},{p.i+q.r}},minus(x,y),{{p.r+q.i},{p.i-q.r}}};
}
inline Z twiddle(int n,int k) {
    return {vdupq_n_f64(__cospi(2.*k/n)),vdupq_n_f64(__sinpi(2.*k/n))};
}
constexpr double cosine32(int k) {
    constexpr double t[] = {1,.980785280403230449,.923879532511286756,.831469612302545237,
                            .707106781186547524,.555570233019602225,.382683432365089772,
                            .195090322016128268,0};
    k &= 31;
    if (k>16) k=32-k;
    return k<=8 ? t[k] : -t[16-k];
}
template<int E>
inline Z rot(Z z) {
    constexpr int k=E&31;
    if constexpr(k>=16) {
        auto a=rot<k-16>(z);
        return {-a.r,-a.i};
    } else if constexpr(k>=8) {
        auto a=rot<k-8>(z);
        return {-a.i,a.r};
    } else if constexpr(k==0) return z;
    else if constexpr(k==4) return {(z.r-z.i)*cosine32(4),(z.r+z.i)*cosine32(4)};
    else return mul(z,{vdupq_n_f64(cosine32(k)),vdupq_n_f64(cosine32(8-k))});
}

template<int N,int Step,class Read>
__attribute__((always_inline)) inline A<N> fft(const Read& read,int off) {
    if constexpr(N==4) {
        return f4(read(off),read(off+Step),read(off+2*Step),read(off+3*Step));
    } else if constexpr(N==8) {
        auto a=fft<4,2*Step>(read,off);
        auto b=fft<4,2*Step>(read,off+Step);
        A<8> out;
        [&]<size_t... K>(std::index_sequence<K...>){
            ((b[K]=rot<4*K>(b[K]),out[K]=plus(a[K],b[K]),out[K+4]=minus(a[K],b[K])),...);
        }(std::make_index_sequence<4>());
        return out;
    } else {
        auto a=fft<N/2,2*Step>(read,off);
        auto b=fft<N/4,4*Step>(read,off+Step);
        auto c=fft<N/4,4*Step>(read,off+3*Step);
        A<N> out;
        auto mix=[&]<int K>(){
            Z u=rot<K*(32/N)>(b[K]);
            Z v=rot<3*K*(32/N)>(c[K]);
            Z p=plus(u,v),q=minus(u,v);
            Z y=a[K+N/4];
            out[K]=plus(a[K],p);
            out[K+N/2]=minus(a[K],p);
            out[K+N/4]={y.r-q.i,y.i+q.r};
            out[K+3*N/4]={y.r+q.i,y.i-q.r};
        };
        [&]<size_t... K>(std::index_sequence<K...>){
            (mix.template operator()<K>(),...);
        }(std::make_index_sequence<N/4>());
        return out;
    }
}

#include "diamond_kernels.hpp"

template<int N,int Step,int Use,class Read>
__attribute__((always_inline)) inline A<N> local(const Read& read,int off) {
    if constexpr(Use==1) return diamond_kernel<N,Step>(read,off);
    else return fft<N,Step>(read,off);
}

struct C1024 {
    alignas(64) Z table[512];
    C1024(){
        for(int j=0;j<32;++j) for(int k=0;k<32;k+=2) {
            table[16*j+k/2]=Z{{__cospi(j*k/512.),__cospi(j*(k+1)/512.)},
                               {__sinpi(j*k/512.),__sinpi(j*(k+1)/512.)}};
        }
    }

    void x32(const double *r,const double *i,double *ro,double *io) const {
        alignas(64) Z tmp[512];
        for(int p=0;p<32;p+=2) {
            auto y=fft<32,32>([&](int j){return load(r,i,j+p);},0);
            #pragma clang loop unroll(full)
            for(int k=0;k<32;k+=2) {
                int ix=16*p+k/2;
                tmp[ix]=mul(low(y[k],y[k+1]),table[ix]);
                tmp[ix+16]=mul(high(y[k],y[k+1]),table[ix+16]);
            }
        }
        for(int k=0;k<16;++k) {
            auto y=fft<32,16>([&](int j){return tmp[j+k];},0);
            #pragma clang loop unroll(full)
            for(int j=0;j<32;++j) store(ro,io,32*j+2*k,y[j]);
        }
    }
};

struct D1024 {
    alignas(64) Z table[512];
    Z phase[16][3];
    D1024() {
        for(int j=0;j<16;++j) for(int k=0;k<64;k+=2)
            table[32*j+k/2]=Z{{__cospi(j*k/512.),__cospi(j*(k+1)/512.)},
                               {__sinpi(j*k/512.),__sinpi(j*(k+1)/512.)}};
        for(int k=0;k<16;++k)for(int j=0;j<3;++j)phase[k][j]=twiddle(64,k*(j+1));
    }
    void x16(const double *r,const double *i,double *ro,double *io) const {
        alignas(64) Z u[512],v[512];
        for(int j=0;j<32;++j) {
            auto y=fft<16,64>([&](int off){return load(r,i,off+2*j);},0);
            #pragma clang loop unroll(full)
            for(int k=0;k<16;++k) u[32*k+j]=y[k];
        }
        for(int k=0;k<16;k+=2) {
            for(int j=0;j<8;++j) {
                auto step=[&](int idx) {
                    const Z *x=u+32*idx+j;
                    auto t=phase[idx];
                    return f4(x[0],mul(x[8],t[0]),mul(x[16],t[1]),mul(x[24],t[2]));
                };
                auto a=step(k),b=step(k+1);
                #pragma clang loop unroll(full)
                for(int l=0;l<4;++l) {
                    int p=64*j+k/2+8*l;
                    v[p]=mul(low(a[l],b[l]),table[p]);
                    v[p+32]=mul(high(a[l],b[l]),table[p+32]);
                }
            }
        }
        for(int k=0;k<32;++k) {
            auto y=fft<16,32>([&](int off){return v[off+k];},0);
            #pragma clang loop unroll(full)
            for(int j=0;j<16;++j) store(ro,io,64*j+2*k,y[j]);
        }
    }
};

struct E1024 {
    alignas(64) Z phase[16][4];
    alignas(64) Z outer[8][64];
    E1024() {
        for(int q=0;q<16;++q)for(int s=0;s<8;s+=2)
            phase[q][s/2]=Z{{__cospi(q*s/64.),__cospi(q*(s+1)/64.)},
                            {__sinpi(q*s/64.),__sinpi(q*(s+1)/64.)}};
        for(int p=1;p<8;++p)for(int k=0;k<128;k+=2)
            outer[p][k/2]=Z{{__cospi(p*k/512.),__cospi(p*(k+1)/512.)},
                            {__sinpi(p*k/512.),__sinpi(p*(k+1)/512.)}};
    }
    template<int First=0,int Middle=0,int Last=0>
    void x8(const double *r,const double *i,double *ro,double *io) const {
        alignas(64) Z S[8][64];
        for(int p=0;p<8;p+=2) {
            alignas(64) Z R[2][16][4];
            for(int q=0;q<16;++q) {
                auto y=local<8,128,First>([&](int j){return load(r,i,j+p+8*q);},0);
                #pragma clang loop unroll(full)
                for(int s=0;s<8;s+=2){
                    R[0][q][s/2]=low(y[s],y[s+1]);
                    R[1][q][s/2]=high(y[s],y[s+1]);
                }
            }
            for(int j=0;j<2;++j)for(int s=0;s<4;++s) {
                auto y=local<16,1,Middle>([&](int q){
                    auto z=R[j][q][s];
                    return q==0 ? z : mul(z,phase[q][s]);
                },0);
                #pragma clang loop unroll(full)
                for(int t=0;t<16;++t) S[p+j][4*t+s]=y[t];
            }
        }
        for(int k=0;k<64;++k) {
            auto y=local<8,1,Last>([&](int p){
                auto z=S[p][k];
                return p==0 ? z : mul(z,outer[p][k]);
            },0);
            #pragma clang loop unroll(full)
            for(int t=0;t<8;++t) store(ro,io,128*t+2*k,y[t]);
        }
    }
};
}

namespace tile {
// General 3-factor layout; a lane is an adjacent input initially, then an
// adjacent frequency. Each numerical codelet is independently replaceable.
template<int P,int Q,int R,int First,int Middle,int Last>
struct Three1024 {
    static_assert(P*Q*R==1024);
    alignas(64) Z phase[Q][R/2],outer[P][Q*R/2];
    Three1024(){
        for(int q=0;q<Q;++q)for(int k=0;k<R;k+=2)
            phase[q][k/2]=Z{{__cospi(2.*q*k/(Q*R)),__cospi(2.*q*(k+1)/(Q*R))},
                           {__sinpi(2.*q*k/(Q*R)),__sinpi(2.*q*(k+1)/(Q*R))}};
        for(int p=1;p<P;++p)for(int k=0;k<Q*R;k+=2)
            outer[p][k/2]=Z{{__cospi(p*k/512.),__cospi(p*(k+1)/512.)},
                           {__sinpi(p*k/512.),__sinpi(p*(k+1)/512.)}};
    }
    void run(const double *r,const double *i,double *ro,double *io) const {
        alignas(64) Z S[P][Q*R/2];
        for(int p=0;p<P;p+=2){
            alignas(64) Z tmp[2][Q][R/2];
            for(int q=0;q<Q;++q){
                auto y=local<R,P*Q,First>([&](int j){return load(r,i,j+p+P*q);},0);
                #pragma clang loop unroll(full)
                for(int s=0;s<R;s+=2){
                    tmp[0][q][s/2]=low(y[s],y[s+1]);
                    tmp[1][q][s/2]=high(y[s],y[s+1]);
                }
            }
            for(int j=0;j<2;++j)for(int s=0;s<R/2;++s){
                auto y=local<Q,1,Middle>([&](int q){auto z=tmp[j][q][s];return q==0?z:mul(z,phase[q][s]);},0);
                #pragma clang loop unroll(full)
                for(int t=0;t<Q;++t) S[p+j][(R/2)*t+s]=y[t];
            }
        }
        for(int k=0;k<Q*R/2;++k){
            auto y=local<P,1,Last>([&](int p){auto z=S[p][k];return p==0?z:mul(z,outer[p][k]);},0);
            #pragma clang loop unroll(full)
            for(int t=0;t<P;++t)store(ro,io,Q*R*t+2*k,y[t]);
        }
    }
};
}
