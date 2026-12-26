// Three-stage mixed radix. Each short transform handles two independent
// columns. Coprime subfactors inside a codelet use Good-Thomas indexing.
#include "smooth.hpp"
#include "../tiled/plan.hpp"
#include "../complex_io.hpp"
#include <algorithm>
#include <numeric>
#include <vector>
namespace abfft::any {
namespace {
using namespace tiled;
#include "../baseline/diamond_kernels.hpp"
#define SM_INLINE __attribute__((always_inline)) inline

SM_INLINE Z plus_c(Z x,Z y,double c){
    return {vfmaq_n_f64(x.r,y.r,c),vfmaq_n_f64(x.i,y.i,c)};
}
SM_INLINE Z times_i(Z a){return {-a.i,a.r};}
template<int D,bool New,class Get>
SM_INLINE A<D> codelet(Get get){
    if constexpr(D==2){
        const auto a=get(0),b=get(1);
        return {add(a,b),sub(a,b)};
    } else if constexpr(D==3){
        constexpr double s=.86602540378443864676;
        const auto x=get(0),a=get(1),b=get(2);
        auto u=add(a,b),v=times_i(sub(a,b));
        auto w=plus_c(x,u,-.5);
        return {add(x,u),plus_c(w,v,s),plus_c(w,v,-s)};
    } else if constexpr(D==5){
        // cos(2 pi/5), cos(4 pi/5), sin(2 pi/5), sin(pi/5) / sin(2 pi/5).
        constexpr double c=.30901699437494742410,d=-.80901699437494742410;
        constexpr double s=.95105651629515357212,t=.61803398874989484820;
        auto x=get(0),a=get(1),b=get(4),u=get(2),v=get(3);
        auto ab=add(a,b),uv=add(u,v),da=times_i(sub(a,b)),du=times_i(sub(u,v));
        auto e=plus_c(plus_c(x,ab,c),uv,d),f=plus_c(plus_c(x,ab,d),uv,c);
        auto o=plus_c(da,du,t),p=plus_c(du,da,-t);
        return {add(x,add(ab,uv)),plus_c(e,o,s),plus_c(f,p,-s),plus_c(f,p,s),plus_c(e,o,-s)};
    } else if constexpr((D&(D-1))==0){
        if constexpr(New)return bridge<D>(get);
        else return diamond_kernel<D,1>(get,0);
    } else {
        // (b*j + a*k)*m/(a*b) == j*(m mod a)/a + k*(m mod b)/b mod 1.
        constexpr int a=D%3==0?3:5,b=D/a;
        static_assert(a*b==D && std::gcd(a,b)==1);
        A<b> tmp[a];
        A<a> out[b];
        #pragma clang loop unroll(full)
        for(int j=0;j<a;++j)tmp[j]=codelet<b,New>([&](int k){return get((b*j+a*k)%D);});
        #pragma clang loop unroll(full)
        for(int k=0;k<b;++k)out[k]=codelet<a,New>([&](int j){return tmp[j][k];});
        A<D> y;
        #pragma clang loop unroll(full)
        for(int m=0;m<D;++m)y[m]=out[m%b][m%a];
        return y;
    }
}
template<bool Packed>
SM_INLINE Z read(const double* x,int n,int j){
    if constexpr(Packed)return abfft::interleaved::load<Z>(x,j);
    else return load(x,x+n,j);
}
template<bool Packed>
SM_INLINE void write(double* x,int n,int j,Z v){
    if constexpr(Packed)abfft::interleaved::store(x,j,v);
    else store(x,x+n,j,v);
}
// At the 10-point boundary the second input of each first-layer pair
// has odd index. Absorb its common real rotation factor in both outputs.
// p=5 can hit cos(theta)=0, so it always uses a full complex product.
struct Scaled10 {
    V cosine[4],tangent[4];
    Z direct[5];
    static bool admissible(int l){
        // A nonzero |cos| is at least sin(pi/2000) for these phases.
        if(l>100)return false;
        for(int p:{1,3,7,9})
            for(int k=0;k<l;++k)if((4*p*k)%(20*l)==10*l)return false;
        return true;
    }
    Scaled10(int l,int k){
        direct[0]=Fast1024::coefficient(5,k,10*l);
        for(int i=1;i<5;++i){
            direct[i]=Fast1024::coefficient(2*i,k,10*l);
            auto z=Fast1024::coefficient((2*i+5)%10,k,10*l);
            cosine[i-1]=z.r;tangent[i-1]=z.i/z.r;
        }
    }
    template<class Get> SM_INLINE A<10> run(Get get) const {
        A<5> u,v;
        auto x=get(0),y=rotate(get(5),direct[0]);
        u[0]=add(x,y);v[0]=sub(x,y);
        #pragma clang loop unroll(full)
        for(int j=1;j<5;++j){
            auto a=rotate(get(2*j),direct[j]),b=get((2*j+5)%10);
            V t=tangent[j-1],d=cosine[j-1];
            auto re=vfmsq_f64(b.r,b.i,t),im=vfmaq_f64(b.i,b.r,t);
            u[j]={vfmaq_f64(a.r,re,d),vfmaq_f64(a.i,im,d)};
            v[j]={vfmsq_f64(a.r,re,d),vfmsq_f64(a.i,im,d)};
        }
        auto a=codelet<5,true>([&](int i){return u[i];});
        auto b=codelet<5,true>([&](int i){return v[i];});
        return {a[0],b[1],a[2],b[3],a[4],b[0],a[1],b[2],a[3],b[4]};
    }
};
struct Twiddles {
    std::vector<Scaled10> ten;
    std::vector<Z> table;
    std::vector<Coeff8> scale;
    Twiddles(int d,int l,bool fuse){
        // p in {1,2,3,5,6,7}, 0 <= k < l. cos(2*pi*p*k/(8*l)) can
        // vanish for mixed l. Only use this specialization when l=2^m.
        if(d==8 && fuse && !(l&(l-1))){
            scale.reserve(l/2);
            for(int i=0;i<l;i+=2)
                scale.push_back(factors8([&](int p){return Fast1024::coefficient(p,i,d*l);}));
        } else if(d==10 && fuse && Scaled10::admissible(l)){
            ten.reserve(l/2);
            for(int i=0;i<l;i+=2)ten.emplace_back(l,i);
        } else {
            table.resize((d-1)*(l/2));
            for(int i=0;i<l;i+=2)for(int p=1;p<d;++p)
                table[(d-1)*(i/2)+p-1]=Fast1024::coefficient(p,i,d*l);
        }
    }
    template<int D, bool New,class Get>
    SM_INLINE A<D> eval(int j,Get get) const {
        if constexpr(D==10 && New)
            if(!ten.empty())return ten[j].run(get);
        if constexpr(D==8 && New)
            if(!scale.empty())return scaled8(get,scale[j]);
        return codelet<D,New>([&](int p){
            auto z=get(p);
            return p?rotate(z,table[j*(D-1)+p-1]):z;
        });
    }
};
using Head=void(*)(int,const double*,Z*);
using Middle=void(*)(int,int,const Twiddles&,const Z*,Z*);
using Tail=void(*)(int,const Twiddles&,const Z*,double*);
template<int R,bool Packed,bool New>
void head(int pq,const double* __restrict x,Z* __restrict tmp){
    for(int j=0;j<pq;j+=2){
        auto y=codelet<R,New>([&](int k){return read<Packed>(x,pq*R,j+pq*k);});
        #pragma clang loop unroll(full)
        for(int s=0;s<R/2;++s){
            tmp[(R/2)*j+s]=low(y[s*2],y[s*2+1]);
            tmp[(R/2)*(j+1)+s]=high(y[s*2],y[s*2+1]);
        }
    }
}
template<int Q,bool New>
void mid(int p,int h,const Twiddles& tw,const Z* __restrict tmp,Z* __restrict stage){
    for(int j=0;j<p;++j)for(int s=0;s<h;++s){
        auto y=tw.eval<Q,New>(s,[&](int q){return tmp[(j+p*q)*h+s];});
        #pragma clang loop unroll(full)
        for(int t=0;t<Q;++t)stage[(t*h+s)*p+j]=y[t];
    }
}
template<int P,bool Packed,bool New>
void tail(int k,const Twiddles& tw,const Z* __restrict stage,double* __restrict dst){
    for(int i=0;i<k;++i){
        auto y=tw.eval<P,New>(i,[&](int j){return stage[i*P+j];});
        #pragma clang loop unroll(full)
        for(int t=0;t<P;++t)write<Packed>(dst,2*P*k,2*(t*k+i),y[t]);
    }
}
#undef SM_INLINE
struct Shape {
    int p,q,r,score;
    bool fresh;
};
constexpr int radices[]={2,3,4,5,6,8,10,12,15,16,20,24,32,40};
std::vector<Shape> choices(size_t n){
    if(n<12 || n>16384 || n%4 || (n&(n-1))==0)return {};
    std::vector<Shape> out;
    for(int p:radices)for(int q:radices)for(int r:radices){
        if(size_t(p*q*r)!=n || r%2 || p*q%2)continue;
        if(p>20 || q>20)continue;
        auto price=[](int d){
            switch(d){
                case 2:return 40; case 3:return 25; case 4:return 10;
                case 5:return 22; case 6:return 10; case 8:return 0;
                case 10:return 7; case 12:return 10; case 16:return 12;
                case 20:return 23; default:return 29;
            }
        };
        int score=price(p)+price(q)+price(r)+(q==8&&!(r&(r-1))?-8:0)
                   +(p>=16?18:0)+(q>=16?12:0)-(r>=16?10:0);
        out.push_back({p,q,r,score,true});
    }
    std::stable_sort(out.begin(),out.end(),[](const Shape&a,const Shape&b){return a.score<b.score;});
    if(out.size()>6)out.resize(6);
    return out;
}
struct Mixed final:Kernel {
    const Shape cfg;
    const int h,k;
    Twiddles m,t;
    std::vector<Z> tmp,stage;
    Head first=nullptr;
    Middle middle=nullptr;
    Tail last=nullptr;
    template<int D,bool New>
    void install(bool packed){
        if constexpr(D%2==0)if(cfg.r==D)
            first=packed?head<D,true,New>:head<D,false,New>;
        if constexpr(D<=20){
            if(cfg.q==D)middle=mid<D,New>;
            if(cfg.p==D)last=packed?tail<D,true,New>:tail<D,false,New>;
        }
    }
    template<bool New>
    void set_kernels(bool packed){
        install<2,New>(packed);install<3,New>(packed);install<4,New>(packed);
        install<5,New>(packed);install<6,New>(packed);install<8,New>(packed);
        install<10,New>(packed);install<12,New>(packed);install<15,New>(packed);
        install<16,New>(packed);install<20,New>(packed);install<24,New>(packed);
        install<32,New>(packed);install<40,New>(packed);
    }
    Mixed(Shape a,bool packed):cfg(a),h(a.r/2),k(h*a.q),
            m(a.q,a.r,a.fresh),t(a.p,a.q*a.r,a.fresh),tmp(a.p*k),stage(a.p*k){
        if(cfg.fresh)set_kernels<true>(packed);
        else set_kernels<false>(packed);
    }
    void run(const double* src,double* dst) override {
        first(cfg.p*cfg.q,src,tmp.data());
        middle(cfg.p,h,m,tmp.data(),stage.data());
        last(k,t,stage.data(),dst);
    }
    std::string label() const override {
        return (cfg.fresh?"smooth-":"old-smooth-")+std::to_string(cfg.r)+"x"+std::to_string(cfg.q)+"x"+std::to_string(cfg.p);
    }
};
}
unsigned smooth_modes(size_t n){return unsigned(choices(n).size());}
std::unique_ptr<Kernel> smooth_old(size_t n,bool packed,unsigned mode){
    auto plans=choices(n);
    if(mode>=plans.size())return nullptr;
    plans[mode].fresh=false;
    return std::make_unique<Mixed>(plans[mode],packed);
}
std::unique_ptr<Kernel> smooth(size_t n,bool packed,unsigned mode){
    auto plans=choices(n);
    if(mode>=plans.size())return nullptr;
    return std::make_unique<Mixed>(plans[mode],packed);
}
}
