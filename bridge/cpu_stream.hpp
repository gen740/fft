#pragma once
#include "cpu_four.hpp"

// Cooley-Tukey with an outer A-point transform. The B*Q*R inner
// transform consumes adjacent input columns directly. Switch lanes from
// adjacent a to adjacent frequencies once, before the Q and B stages.
// Keep the B*Q*R transform local and finish the A outputs in strips.
namespace tile {
template<int A0,int B,int Q,int R,int Block=1,int Lo=A0,int Width=2,bool Early=false>
struct Stream {
    static constexpr int L=Q*R, M=B*L, N=A0*M, Pitch=M/2+4;
    static_assert(M%(2*Block)==0 && A0%Lo==0 && Width>=2 && Width%2==0 && A0%Width==0);
    static_assert(A0<=32 && B<=32 && Q<=32 && R<=32);
    alignas(128) Z first[Q][R/2], middle[B][L/2];
    alignas(128) std::array<Z,Lo*M/2> lo;
    alignas(128) std::array<Z,Lo==A0?0:A0/Lo*M/2> hi;
    alignas(128) Z tmp[A0*Pitch];
    Stream() {
        for(int q=0;q<Q;++q)for(int k=0;k<R;k+=2)first[q][k/2]=phase_pair(L,q,k);
        for(int b=0;b<B;++b)for(int k=0;k<L;k+=2)middle[b][k/2]=phase_pair(M,b,k);
        for(int k=0;k<M;k+=2) {
            for(int a=0;a<Lo;++a)lo[Early ? a*(M/2)+k/2 : k/2*Lo+a]=phase_pair(N,a,k);
            if constexpr(Lo<A0) for(int h=0;h<A0/Lo;++h)
                hi[Early ? h*(M/2)+k/2 : k/2*(A0/Lo)+h]=phase_pair(N,h*Lo,k);
        }
    }
    // Coefficients only. Scratch includes A0*Pitch vector pairs and a local panel.
    size_t bytes() const {
        return sizeof(first)+sizeof(middle)+sizeof(Z)*(lo.size()+hi.size());
    }
    void apply(const double *r,const double *i,double *ro,double *io) {
        for(int a=0;a<A0;a+=Width){
            alignas(128) Z panel[Width][B][L/2+4];
            for(int b=0;b<B;++b){
                alignas(128) Z x[Width][Q][R/2];
                for(int q=0;q<Q;++q)for(int p=0;p<Width;p+=2){
                    auto y=fft<R,A0*B*Q>([&](int j){
                        return load(r,i,a+p+A0*(b+B*q)+j);
                    },0);
                    #pragma clang loop unroll(full)
                    for(int k=0;k<R;k+=2){
                        x[p][q][k/2]=low(y[k],y[k+1]);
                        x[p+1][q][k/2]=high(y[k],y[k+1]);
                    }
                }
                for(int j=0;j<Width;++j)for(int s=0;s<R/2;++s){
                    auto y=fft<Q,1>([&](int q) {
                        Z v=x[j][q][s];
                        return q==0 ? v : mul(v,first[q][s]);
                    },0);
                    #pragma clang loop unroll(full)
                    for(int t=0;t<Q;++t)panel[j][b][t*(R/2)+s]=y[t];
                }
            }
            for(int j=0;j<Width;++j)for(int k=0;k<L/2;++k){
                auto y=fft<B,1>([&](int b) {
                    Z v=panel[j][b][k];
                    return b==0 ? v : mul(v,middle[b][k]);
                },0);
                #pragma clang loop unroll(full)
                for(int h=0;h<B;++h){
                    int d=(L/2)*h+k,t=a+j;
                    Z z=y[h];
                    if constexpr(Early){
                        z=mul(z,lo[(t%Lo)*(M/2)+d]);
                        if constexpr(Lo<A0)z=mul(z,hi[(t/Lo)*(M/2)+d]);
                    }
                    tmp[t*Pitch+d]=z;
                }
            }
        }
        for(int base=0;base<M/2;base+=Block){
            alignas(128) Z rows[A0][Block];
            #pragma clang loop unroll(disable)
            for(int j=0;j<Block;++j){
                int k=base+j;
                auto y=fft<A0,1>([&](int a){
                    Z z=tmp[a*Pitch+k];
                    if constexpr(Early)return z;
                    if(a%Lo)z=mul(z,lo[k*Lo+a%Lo]);
                    if constexpr(Lo<A0) if(a>=Lo)z=mul(z,hi[k*(A0/Lo)+a/Lo]);
                    return z;
                },0);
                #pragma clang loop unroll(full)
                for(int a=0;a<A0;++a){
                    if constexpr(Block==1)store(ro,io,a*M+2*k,y[a]);
                    else rows[a][j]=y[a];
                }
            }
            if constexpr(Block>1)for(int a=0;a<A0;++a){
                #pragma clang loop unroll(full)
                for(int j=0;j<Block;++j)store(ro,io,a*M+2*(base+j),rows[a][j]);
            }
        }
    }
};
}
