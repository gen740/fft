#pragma once
#include "../plan.hpp"
#include "../../complex_io.hpp"
namespace bridge65536::fused {
using namespace tile;
#include "../../tiled/kernels.hpp"

// x[d+8*g] first gets phase k*g/(8*G*L/8), then k*d/(8*G*L) is
// combined with the internal phase p*d/(8*G). In the other order
// the first transform is scaled8 on g in x[d+G*g].
template<int G,int L,int Mode>
struct Stage{
    static constexpr int N=8*G;
    alignas(128) Z phase[Mode==0?N:G][L/2];
    alignas(128) Coeff8 tab[Mode==0?1:(Mode==1?G:1)][L/2];
    Stage(){
        for(int k=0;k<L;k+=2){
            if constexpr(Mode==0){
                for(int t=0;t<N;++t)phase[t][k/2]=phase_pair(N*L,t,k);
            } else if constexpr(Mode==1){
                for(int p=0;p<G;++p){
                    phase[p][k/2]=phase_pair(G*L,p,k);
                    tab[p][k/2]=factors8([&](int d){return phase_pair(N*L,d,k+L*p);});
                }
            } else {
                for(int d=0;d<G;++d)phase[d][k/2]=phase_pair(N*L,d,k);
                tab[0][k/2]=factors8([&](int g){return phase_pair(8*L,g,k);});
            }
        }
    }
    template<class Read>
    __attribute__((always_inline)) inline A<N> eval(int k,const Read& read) const {
        if constexpr(Mode==0){
            auto rotated=[&](int t){auto z=read(t);return t?mul(z,phase[t][k]):z;};
            if constexpr(N==32)return middle32<6,1>(rotated);
            else return kernel<1,16>(rotated);
        } else if constexpr(Mode==1){
            std::array<A<G>,8> u;
            #pragma clang loop unroll(full)
            for(int d=0;d<8;++d){
                auto v=[&](int g){auto z=read(d+8*g);return g?mul(z,phase[g][k]):z;};
                if constexpr(G==2){
                    auto x=v(0),y=v(1);
                    u[d]={plus(x,y),minus(x,y)};
                } else u[d]=f4(v(0),v(1),v(2),v(3));
            }
            A<N> out;
            #pragma clang loop unroll(full)
            for(int p=0;p<G;++p){
                auto y=scaled8([&](int d){return u[d][p];},tab[p][k]);
                #pragma clang loop unroll(full)
                for(int t=0;t<8;++t)out[p+t*G]=y[t];
            }
            return out;
        } else {
            std::array<A<8>,G> u;
            #pragma clang loop unroll(full)
            for(int d=0;d<G;++d){
                u[d]=scaled8([&](int g){return read(d+G*g);},tab[0][k]);
                if(d){
                    #pragma clang loop unroll(full)
                    for(int t=0;t<8;++t)u[d][t]=mul(u[d][t],phase[d][k]);
                }
            }
            A<N> out;
            auto end=[&]<int T>(){
                auto x=u[0][T],y=rot<T*32/N>(u[1][T]);
                if constexpr(G==2){
                    out[T]=plus(x,y);out[T+8]=minus(x,y);
                } else {
                    auto a=f4(x,y,rot<2*T>(u[2][T]),rot<3*T>(u[3][T]));
                    #pragma clang loop unroll(full)
                    for(int d=0;d<4;++d)out[T+8*d]=a[d];
                }
            };
            [&]<size_t... T>(std::index_sequence<T...>){
                (end.template operator()<T>(),...);
            }(std::make_index_sequence<8>());
            return out;
        }
    }
};
template<int Q,int B,int C,int R=1,int Pad=1>
struct Plan {
    static constexpr int N=65536,Row=64+Pad;
    Stage<2,8,Q> first;
    Stage<4,128,B> mid;
    Stage<2,4096,C> last;
    alignas(128) Z panel[16][32*Row+8];

    template<bool Packed=false>
    void apply(const double *__restrict r,const double *__restrict i,
               double *__restrict ro,double *__restrict io){
        for(int b=0;b<32;++b){
            alignas(128) Z x[16][16][4];
            for(int o=0;o<128;++o){
                int q=o/8,p=2*(o%8);
                auto y=kernel<R,8>([&](int j){
                    if constexpr(Packed)
                        return abfft::interleaved::load<Z>(r,p+16*(b+32*(q+16*j)));
                    else return load(r,i,p+16*(b+32*(q+16*j)));
                });
                #pragma clang loop unroll(full)
                for(int k=0;k<8;k+=2){
                    x[p][q][k/2]=low(y[k],y[k+1]);
                    x[p+1][q][k/2]=high(y[k],y[k+1]);
                }
            }
            for(int j=0;j<16;++j)for(int s=0;s<4;++s){
                auto y=first.eval(s,[&](int q){return x[j][q][s];});
                #pragma clang loop unroll(full)
                for(int t=0;t<16;++t)panel[j][b*Row+t*4+s]=y[t];
            }
        }
        for(int j=0;j<16;++j)for(int k=0;k<64;++k){
            auto y=mid.eval(k,[&](int b){return panel[j][b*Row+k];});
            #pragma clang loop unroll(full)
            for(int h=0;h<32;++h){
                Z z=y[h];
                if constexpr(C==0)z=mul(z,last.phase[j][64*h+k]);
                panel[j][h*Row+k]=z;
            }
        }
        for(int base=0;base<2048;base+=64){
            alignas(128) Z rows[16][64];
            #pragma clang loop unroll(disable)
            for(int j=0;j<64;++j){
                auto read=[&](int c){return panel[c][(base/64)*Row+j];};
                auto y=[&](){
                    if constexpr(C==0)return kernel<1,16>(read);
                    else return last.eval(base+j,read);
                }();
                #pragma clang loop unroll(full)
                for(int v=0;v<16;++v)rows[v][j]=y[v];
            }
            for(int v=0;v<16;++v){
                #pragma clang loop unroll(full)
                for(int j=0;j<64;++j){
                    if constexpr(Packed) abfft::interleaved::store(ro,v*4096+2*(base+j),rows[v][j]);
                    else store(ro,io,v*4096+2*(base+j),rows[v][j]);
                }
            }
        }
    }
};
}

namespace bridge65536 {
using Scaled65536=fused::Plan<1,1,0,1,4>;
}
