#pragma once
#include "../../cpu_four.hpp"

namespace bridge65536 {
using namespace tile;
#include "codelets.inc"
#include "k32.inc"

// Positive exponent, natural order, distinct split-complex arrays. One plan
// owns its workspace. Five transform radices R, Q, B, C, D. Mask bits select
// the generated codelet independently at each stage in transform order.
template<int D, int C, int B, int Q, int R, int Width, int Block,
         int Mask=31, int Kind=1, int Lo=D*C, bool Early=false, int Pad=4, bool Small=false, bool Flat=false, int Middle=0, bool Reuse=false, int RowPad=4>
struct Plan {
    static constexpr int A0=D*C, L=Q*R, M=B*L, N=A0*M, Pitch=M/2+Pad;
    static_assert(N==65536 && M%(2*Block)==0 && A0%Lo==0 && Width%2==0 && A0%Width==0);
    alignas(128) Z first[Q][R/2], middle[B][L/2], last[D][C];
    alignas(128) std::array<Z,Small?A0*L/2:Lo*M/2> lo;
    alignas(128) std::array<Z,Small?A0*B:(Lo==A0?0:A0/Lo*M/2)> hi;
    static_assert(!Reuse || (Width==A0 && Block==L/2 && D==1));
    alignas(128) Z tmp[Reuse?1:A0][Reuse?1:Pitch];

    static constexpr int Row=L/2+RowPad, Slab=B*Row+(Reuse?Pad:0);
    alignas(128) Z panel[Width][Slab];
    Plan() {
        for(int q=0;q<Q;++q)for(int k=0;k<R;k+=2)first[q][k/2]=phase_pair(L,q,k);
        for(int b=0;b<B;++b)for(int k=0;k<L;k+=2)middle[b][k/2]=phase_pair(M,b,k);
        for(int d=0;d<D;++d)for(int v=0;v<C;++v)last[d][v]=twiddle(A0,d*v);
        if constexpr(Small){
            for(int a=0;a<A0;++a){
                for(int k=0;k<L;k+=2)lo[a*(L/2)+k/2]=phase_pair(N,a,k);
                for(int b=0;b<B;++b)hi[a*B+b]=twiddle(N,a*b*L);
            }
        } else for(int k=0;k<M;k+=2) {
            for(int a=0;a<Lo;++a)lo[a*(M/2)+k/2]=phase_pair(N,a,k);
            if constexpr(Lo<A0)for(int h=0;h<A0/Lo;++h)hi[h*(M/2)+k/2]=phase_pair(N,h*Lo,k);
        }
    }
    __attribute__((always_inline)) inline Z rotate(Z z,int t,int k) const {
        if constexpr(Small){
            z=mul(z,lo[t*(L/2)+(k%(L/2))]);
            return mul(z,hi[t*B+k/(L/2)]);
        } else {
        z=mul(z,lo[(t%Lo)*(M/2)+k]);
        if constexpr(Lo<A0)z=mul(z,hi[(t/Lo)*(M/2)+k]);
        return z;
        }
    }
    void apply(const double *__restrict r,const double *__restrict i,
               double *__restrict ro,double *__restrict io) {
        for(int a=0;a<A0;a+=Width){
            for(int b=0;b<B;++b){
                alignas(128) Z x[Width][Q][R/2];
                for(int o=0;o<Q*Width/2;++o){
                    int q=Flat ? o%Q : o/(Width/2),p=2*(Flat ? o/Q : o%(Width/2));
                    auto y=kernel<(Mask&1)?Kind:0,R>([&](int j){
                        return load(r,i,a+p+A0*(b+B*(q+Q*j)));
                    });
                    #pragma clang loop unroll(full)
                    for(int k=0;k<R;k+=2){
                        x[p][q][k/2]=low(y[k],y[k+1]);
                        x[p+1][q][k/2]=high(y[k],y[k+1]);
                    }
                }
                for(int j=0;j<Width;++j)for(int s=0;s<R/2;++s){
                    auto y=kernel<(Mask&2)?Kind:0,Q>([&](int q) {
                        Z v=x[j][q][s];
                        return q==0 ? v : mul(v,first[q][s]);
                    });
                    #pragma clang loop unroll(full)
                    for(int t=0;t<Q;++t)panel[j][b*Row+t*(R/2)+s]=y[t];
                }
            }
            for(int j=0;j<Width;++j)for(int k=0;k<L/2;++k){
                auto read=[&](int b) {
                    Z v=panel[j][b*Row+k];
                    return b==0 ? v : mul(v,middle[b][k]);
                };
                auto y=[&](){
                    if constexpr(B==32)return middle32<Middle,Kind>(read);
                    else return kernel<(Mask&4)?Kind:0,B>(read);
                }();
                #pragma clang loop unroll(full)
                for(int h=0;h<B;++h){
                    int s=(L/2)*h+k,t=a+j;
                    Z z=y[h];
                    if constexpr(Early)z=rotate(z,t,s);
                    if constexpr(Reuse)panel[t][h*Row+k]=z;
                    else tmp[t][s]=z;
                }
            }
        }
        for(int base=0;base<M/2;base+=Block){
            if constexpr(D==1) {
                alignas(128) Z rows[C][Block];
                #pragma clang loop unroll(disable)
                for(int j=0;j<Block;++j){
                    int k=base+j;
                    auto y=kernel<(Mask&8)?Kind:0,C>([&](int c){
                        Z z;
                        if constexpr(Reuse)z=panel[c][(base/Block)*Row+j];
                        else z=tmp[c][k];
                        if constexpr(!Early)z=rotate(z,c,k);
                        return z;
                    });
                    #pragma clang loop unroll(full)
                    for(int v=0;v<C;++v){
                        if constexpr(Block==1)store(ro,io,v*M+2*k,y[v]);
                        else rows[v][j]=y[v];
                    }
                }
                if constexpr(Block>1)for(int v=0;v<C;++v) {
                    #pragma clang loop unroll(full)
                    for(int j=0;j<Block;++j)store(ro,io,v*M+2*(base+j),rows[v][j]);
                }
            } else {
            alignas(128) Z rows[C][D][Block];
            for(int d=0;d<D;++d)for(int j=0;j<Block;++j){
                int k=base+j;
                auto y=kernel<(Mask&8)?Kind:0,C>([&](int c){
                    int t=d+D*c;
                    Z z=tmp[t][k];
                    if constexpr(!Early)z=rotate(z,t,k);
                    return z;
                });
                #pragma clang loop unroll(full)
                for(int v=0;v<C;++v)rows[v][d][j]=y[v];
            }
            for(int v=0;v<C;++v)for(int j=0;j<Block;++j){
                auto y=kernel<(Mask&16)?Kind:0,D>([&](int d){
                    Z z=rows[v][d][j];
                    return d==0 ? z : mul(z,last[d][v]);
                });
                #pragma clang loop unroll(full)
                for(int w=0;w<D;++w)store(ro,io,(v+C*w)*M+2*(base+j),y[w]);
            }
            }
        }
    }
};
}

namespace bridge65536 {
// One heap-allocated instance per concurrent transform.
using FFT65536=Plan<1,16,32,16,8,16,64,11,1,16,true,8,false,false,6,true,1>;
}
