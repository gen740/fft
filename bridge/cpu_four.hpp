#pragma once
#include "cpu_tile.hpp"
#include <vector>

namespace tile {
inline Z phase_pair(int n,int j,int k) {
    return Z{{__cospi((2.*j*k)/n),__cospi((2.*j*(k+1))/n)},
             {__sinpi((2.*j*k)/n),__sinpi((2.*j*(k+1))/n)}};
}

// x[p + P(q + Q*r)]. First R and Q, then B and A over p. After the first
// radix, the lanes are neighbouring frequencies rather than neighbouring p.
template<int A0,int B,int Q,int R,int Padding=4>
struct Four {
    enum {P=A0*B,L=Q*R,N=P*L,Pitch=L/2+Padding};
    alignas(64) Z first[Q][R/2],last[A0][B];
    std::vector<Z> outer,tmp;
    Four():outer(N/2),tmp(P*Pitch) {
        for(int q=0;q<Q;++q)for(int s=0;s<R;s+=2)
            first[q][s/2]=phase_pair(L,q,s);
        for(int a=0;a<A0;++a)for(int b=0;b<B;++b)
            last[a][b]=twiddle(P,a*b);
        for(int p=0;p<P;++p)for(int k=0;k<L;k+=2)
            outer[k/2*P+p]=phase_pair(N,p,k);
    }
    size_t bytes() const {return sizeof(first)+sizeof(last)+sizeof(Z)*outer.size();}
    void transform(const double *r,const double *i,double *ro,double *io) {
        for(int p=0;p<P;p+=2) {
            alignas(64) Z cache[2][Q][R/2];
            for(int q=0;q<Q;++q) {
                auto y=fft<R,P*Q>([&](int j){return load(r,i,j+p+P*q);},0);
                #pragma clang loop unroll(full)
                for(int s=0;s<R;s+=2){
                    cache[0][q][s/2]=low(y[s],y[s+1]);
                    cache[1][q][s/2]=high(y[s],y[s+1]);
                }
            }
            for(int j=0;j<2;++j)for(int s=0;s<R/2;++s) {
                auto y=fft<Q,1>([&](int q){
                    auto z=cache[j][q][s];
                    return q==0 ? z : mul(z,first[q][s]);
                },0);
                #pragma clang loop unroll(full)
                for(int t=0;t<Q;++t) tmp[(p+j)*Pitch+(R/2)*t+s]=y[t];
            }
        }
        for(int k=0;k<L/2;++k) {
            alignas(64) Z cache[A0][B];
            for(int a=0;a<A0;++a) {
                auto y=fft<B,A0>([&](int j){
                    int p=a+j;
                    return mul(tmp[p*Pitch+k],outer[k*P+p]);
                },0);
                #pragma clang loop unroll(full)
                for(int b=0;b<B;++b) cache[a][b]=y[b];
            }
            for(int b=0;b<B;++b) {
                auto y=fft<A0,1>([&](int a){
                    auto z=cache[a][b];
                    return a==0 ? z : mul(z,last[a][b]);
                },0);
                #pragma clang loop unroll(full)
                for(int t=0;t<A0;++t)store(ro,io,2*k+L*(b+B*t),y[t]);
            }
        }
    }
};

template<int P>
struct Inner1024 {
    static constexpr int Pitch=1040;
    E1024 inner;
    alignas(64) double rows[4][Pitch];
    std::vector<Z> angle;
    std::vector<double> t,u;
    Z phase[8][8];
    Inner1024():angle(512*P),t(P*Pitch),u(P*Pitch) {
        for(int k=0;k<1024;k+=2)for(int p=0;p<P;++p)
            angle[k/2*P+p]=phase_pair(P*1024,p,k);
        for(int a=0;a<8;++a)for(int b=0;b<8;++b)
            phase[a][b]=twiddle(64,a*b);
    }
    size_t bytes() const {return sizeof(inner)+sizeof(phase)+sizeof(Z)*angle.size();}
    void apply(const double *r,const double *i,double *ro,double *io) {
        for(int p=0;p<P;p+=4) {
            for(int j=0;j<1024;j+=2) {
                auto a=load(r,i,j*P+p),b=load(r,i,j*P+p+P);
                store(rows[0],rows[1],j,low(a,b));
                store(rows[2],rows[3],j,high(a,b));
                auto c=load(r,i,j*P+p+2),d=load(r,i,j*P+p+P+2);
                store(t.data()+(p+2)*Pitch,u.data()+(p+2)*Pitch,j,low(c,d));
                store(t.data()+(p+3)*Pitch,u.data()+(p+3)*Pitch,j,high(c,d));
            }
            for(int h=0;h<2;++h)inner.x8(rows[h*2],rows[h*2+1],t.data()+(p+h)*Pitch,u.data()+(p+h)*Pitch);
            for(int h=2;h<4;++h) {
                auto re=t.data()+(p+h)*Pitch,im=u.data()+(p+h)*Pitch;
                // The 8x16x8 kernel reads all inputs before the first store.
                inner.x8(re,im,re,im);
            }
        }
        for(int k=0;k<1024;k+=2) {
            auto read=[&](int p){
                auto z=load(t.data(),u.data(),p*Pitch+k);
                return p==0 ? z : mul(z,angle[k/2*P+p]);
            };
            if constexpr(P<=32){
                auto y=fft<P,1>(read,0);
                #pragma clang loop unroll(full)
                for(int j=0;j<P;++j)store(ro,io,k+1024*j,y[j]);
            } else {
                alignas(64) Z cache[8][8];
                for(int a=0;a<8;++a) {
                    auto y=fft<8,8>(read,a);
                    for(int b=0;b<8;++b)cache[a][b]=y[b];
                }
                for(int b=0;b<8;++b) {
                    auto y=fft<8,1>([&](int a){return mul(cache[a][b],phase[a][b]);},0);
                    for(int j=0;j<8;++j)store(ro,io,k+1024*(b+8*j),y[j]);
                }
            }
        }
    }
};
}
