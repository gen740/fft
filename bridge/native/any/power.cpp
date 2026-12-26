// Two to four radix stages. Every DFT is positive-exponent, unnormalized.
// A lane pair represents adjacent input columns, then adjacent frequencies.
#include "power.hpp"
#include "../complex_io.hpp"
#include "../tiled/plan.hpp"

namespace abfft::any {
namespace {
using namespace tiled;
#include "../baseline/diamond_kernels.hpp"

// The paired control keeps the exact external factorization, tile layout,
// output blocking, and choice of first-stage family. It applies rotations
// explicitly, then the previous Diamond codelet for each twiddled DFT.
template<int D,int L>
struct Diamond {
    alignas(128) std::conditional_t<D==1,char,Z[L/2][D]> phase;
    Diamond(){
        if constexpr(D>1)for(int k=0;k<L/2;++k)for(int d=1;d<D;++d)
            phase[k][d]=Fast1024::coefficient(d,2*k,D*L);
    }
    template<class Get> __attribute__((always_inline)) A<D> eval(const Get& get,int k) const {
        if constexpr(D==1)return {get(0)};
        else return diamond_kernel<D,1>([&](int d){
            return d?rotate(get(d),phase[k][d]):get(0);
        },0);
    }
};

template<int D,int L>
struct Twiddles {
    static_assert(D==1 || D==4 || D==8 || D==16 || D==32);
    static constexpr int G=D>=8?D/8:D;
    static constexpr int H=D==1?1:L/2;
    // Absorb each set of eight rotations through the 47-operation FFT8.
    alignas(128) std::conditional_t<(D>=8), Coeff8[G][H], char> coeff;
    alignas(128) std::conditional_t<(G>1), Z[H][G], char> phase;
    Twiddles(){
        for(int k=0;k<H;++k){
            if constexpr(G>1)for(int g=1;g<G;++g)
                phase[k][g]=Fast1024::coefficient(g,2*k,G*L);
            if constexpr(D>=8)for(int p=0;p<G;++p)
                coeff[p][k]=factors8([&](int a){return Fast1024::coefficient(a,2*k+L*p,D*L);});
        }
    }
    template<class Get> __attribute__((always_inline)) A<D> eval(const Get& get,int k) const {
        if constexpr(D==1)return {get(0)};
        if constexpr(D==4)return plain<4>([&](int j){
            return j?rotate(get(j),phase[k][j]):get(0);
        });
        if constexpr(D==8)return scaled8(get,coeff[0][k]);
        if constexpr(D>8){
            // d = a+8g. First DFT in g with phase k/(G*L), then DFT
            // in a with phase (k+L*p)/(D*L), p being the inner frequency.
            std::array<A<G>,8> u;
            #pragma clang loop unroll(full)
            for(int a=0;a<8;++a){
                auto src=[&](int g){return g?rotate(get(a+8*g),phase[k][g]):get(a);};
                if constexpr(G==2){
                    auto x=src(0),y=src(1); u[a]={add(x,y),sub(x,y)};
                } else u[a]=plain<4>(src);
            }
            A<D> z;
            #pragma clang loop unroll(full)
            for(int p=0;p<G;++p){
                auto v=scaled8([&](int a){return u[a][p];},coeff[p][k]);
                #pragma clang loop unroll(full)
                for(int t=0;t<8;++t)z[p+t*G]=v[t];
            }
            return z;
        }
    }
};

template<bool Old,int D,int L>
using Tables=std::conditional_t<Old,Diamond<D,L>,Twiddles<D,L>>;

// Input j = p + P*(b + B*(q + Q*r)). Execution order R,Q,B,P.
// Frequency k = s + R*(t + Q*(h + B*u)). D=1 skips a stage.
template<bool Old,int P,int B,int Q,int R,int First,int Late=0>
struct Plan final : Kernel {
    static constexpr int N=P*B*Q*R, H=R/2, K=H*Q;
    static constexpr int pitch=K+(B==1?0:4);
    Tables<Old,Q,R> qstep;
    Tables<Old,B,R*Q> bstep;
    struct OutputRotation {
        alignas(128) Z phases[P][B][K];
        OutputRotation(){
            for(int p=0;p<P;++p)for(int h=0;h<B;++h)for(int k=0;k<K;++k)
                phases[p][h][k]=Fast1024::coefficient(p,2*(K*h+k),N);
        }
    };
    std::conditional_t<Late==1,OutputRotation,Tables<Old,P,B*R*Q>> pstep;
    alignas(128) Z panel[B*pitch*P];
    bool packed;
    explicit Plan(bool interleaved):packed(interleaved){}
    std::string label() const override {
        std::string s=(Old?"diamond":"tile")+std::to_string(R)+(First?(Old?"d":"b"):"p");
        for(int d:{Q,B,P})if(d!=1)s+="x"+std::to_string(d);
        return s+(Late==1?"f":Late==2?"t":"");
    }
    template<int D,int Use,class Get>
    static __attribute__((always_inline)) A<D> local_dft(const Get& get){
        if constexpr(Old && Use)return diamond_kernel<D,1>(get,0);
        else return local<D,Use>(get);
    }
    static constexpr int at(int p,int b,int k){
        if constexpr(B==1)return k*P+p;
        return (p*B+b)*pitch+k;
    }
    template<bool Packed>
    __attribute__((noinline)) void head(const double* __restrict x){
        constexpr int W=Late?P:2;
        for(int b=0;b<B;++b)for(int base=0;base<P;base+=W){
            alignas(128) Z tmp[W][H][Q];
            for(int z=0;z<Q*W/2;++z){
                int q=z/(W/2),l=2*(z%(W/2)),p=base+l;
                auto y=local_dft<R,First>([&](int j){
                    int d=p+P*(b+B*(q+Q*j));
                    if constexpr(Packed)return interleaved::load<Z>(x,d);
                    else return load(x,x+N,d);
                });
                #pragma clang loop unroll(full)
                for(int s=0;s<H;++s){
                    tmp[l][s][q]=low(y[2*s],y[2*s+1]);
                    tmp[l+1][s][q]=high(y[2*s],y[2*s+1]);
                }
            }
            for(int l=0;l<W;++l)for(int s=0;s<H;++s){
                auto y=qstep.eval([&](int q){return tmp[l][s][q];},s);
                #pragma clang loop unroll(full)
                for(int t=0;t<Q;++t)panel[at(base+l,b,H*t+s)]=y[t];
            }
        }
    }
    __attribute__((noinline)) void middle(){
        // For each (p,k), these B slots are read once and then reused.
        for(int p=0;p<P;++p)for(int k=0;k<K;++k){
            auto y=bstep.eval([&](int b){return panel[at(p,b,k)];},k);
            #pragma clang loop unroll(full)
            for(int h=0;h<B;++h){
                if constexpr(Late==1)y[h]=rotate(y[h],pstep.phases[p][h][k]);
                panel[at(p,h,k)]=y[h];
            }
        }
    }
    template<bool Packed>
    __attribute__((noinline)) void tail(double* __restrict dst) const {
        constexpr int Block=K<=64?K:64;
        for(int h=0;h<B;++h)for(int start=0;start<K;start+=Block){
            alignas(128) Z rows[P][Block];
            #pragma clang loop unroll(disable)
            for(int j=0;j<Block;++j){
                int k=start+j;
                auto get=[&](int p){return panel[at(p,h,k)];};
                auto y=[&](){
                    if constexpr(Late==1)return local_dft<P,1>(get);
                    else return pstep.eval(get,K*h+k);
                }();
                #pragma clang loop unroll(full)
                for(int u=0;u<P;++u){
                    if constexpr(Late)rows[u][j]=y[u];
                    else{
                        int d=2*(k+K*(h+B*u));
                        if constexpr(Packed)interleaved::store(dst,d,y[u]);
                        else store(dst,dst+N,d,y[u]);
                    }
                }
            }
            if constexpr(Late)for(int u=0;u<P;++u){
                #pragma clang loop unroll(full)
                for(int j=0;j<Block;++j){
                    int d=2*(start+j+K*(h+B*u));
                    if constexpr(Packed)interleaved::store(dst,d,rows[u][j]);
                    else store(dst,dst+N,d,rows[u][j]);
                }
            }
        }
    }
    void run(const double* src,double* dst) override {
        if(packed)head<true>(src);else head<false>(src);
        if constexpr(B>1)middle();
        if(packed)tail<true>(dst);else tail<false>(dst);
    }
};

using Maker=std::unique_ptr<Kernel>(*)(bool,bool);
template<int P,int B,int Q,int R,int First,int Late=0>
std::unique_ptr<Kernel> build(bool packed,bool old){
    if(old)return std::make_unique<Plan<true,P,B,Q,R,First,Late>>(packed);
    return std::make_unique<Plan<false,P,B,Q,R,First,Late>>(packed);
}
struct Family {size_t n; Maker variants[3];};
constexpr Family families[]={
    {32,{build<8,1,1,4,1>,build<4,1,1,8,1>}},
    {64,{build<8,1,1,8,0>,build<8,1,1,8,1>,build<4,1,1,16,1>}},
    {128,{build<8,1,1,16,1>,build<8,1,1,16,0>,build<16,1,1,8,1>}},
    {256,{build<8,1,1,32,1>,build<8,1,4,8,1>,build<16,1,1,16,0>}},
    {512,{build<8,1,8,8,0>,build<8,1,8,8,1>,build<8,1,4,16,0>}},
    {1024,{build<8,1,8,16,0>,build<8,1,8,16,1>,build<8,1,16,8,1>}},
    {2048,{build<8,1,16,16,0>,build<16,1,8,16,0>,build<8,1,8,32,1>}},
    {4096,{build<8,8,8,8,0>,build<8,8,8,8,1>,build<16,1,16,16,0>}},
    {8192,{build<16,8,8,8,1,1>,build<8,8,8,16,0,2>,build<8,8,8,16,0>}},
    {16384,{build<8,16,16,8,1,2>,build<16,8,8,16,0,1>,build<16,16,8,8,1,1>}},
    {32768,{build<16,16,16,8,1,1>,build<16,16,16,8,1,2>,build<16,16,8,16,0,1>}}
};
std::unique_ptr<Kernel> make_power(size_t n,bool packed,unsigned mode,bool old){
    for(auto& f:families)if(f.n==n && mode<std::size(f.variants) && f.variants[mode])
        return f.variants[mode](packed,old);
    return nullptr;
}
}
unsigned power_modes(size_t n){
    for(auto& f:families)if(f.n==n){
        unsigned m=0;
        for(auto v:f.variants)m+=v!=nullptr;
        return m;
    }
    return 0;
}
std::unique_ptr<Kernel> power(size_t n,bool packed,unsigned mode){
    return make_power(n,packed,mode,false);
}
std::unique_ptr<Kernel> power_old(size_t n,bool packed,unsigned mode){
    return make_power(n,packed,mode,true);
}
}
