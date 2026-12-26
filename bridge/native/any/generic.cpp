// A mixed-radix Stockham pass, using the exact old and new short circuits.
// The only terminal loop over a prime radix has a constant bound of 13.
#include "generic.hpp"
#include "../tiled/plan.hpp"
#include "../complex_io.hpp"
#include <bit>
#include <algorithm>
#include <stdexcept>
#include <numeric>
namespace abfft::any {
namespace {
using namespace tiled;
#include "../baseline/diamond_kernels.hpp"
inline Z zipload(const double* x,int n,int j,bool packed,bool two){
    if(two) return packed ? interleaved::load<Z>(x,j) : load(x,x+n,j);
    return packed? Z{{x[2*j],0.},{x[2*j+1],0.}} : Z{{x[j],0.},{x[n+j],0.}};
}
inline void single(double* y,int n,int j,Z z,bool packed,int lane){
    if(packed){y[2*j]=z.r[lane];y[2*j+1]=z.i[lane];}
    else{y[j]=z.r[lane];y[n+j]=z.i[lane];}
}
inline void write2(double* y,int n,int j,Z z,bool packed){
    if(packed) interleaved::store(y,j,z);
    else store(y,y+n,j,z);
}
inline Z times_i(Z u){return {-u.i,u.r};}
inline Z axpy(Z a,Z b,double t){
    return {vfmaq_n_f64(a.r,b.r,t),vfmaq_n_f64(a.i,b.i,t)};
}
struct Pass{
    int n,l,r,m;
    bool old,scaled;
    std::vector<Z> phase,roots;
    std::vector<Coeff8> tables;
    Pass(int n,int l,int r,bool legacy,bool absorb):n(n),l(l),r(r),m(n/(l*r)),old(legacy),
          scaled(!legacy && absorb && r==8 && l>1 && std::has_single_bit(unsigned(l))){
        if(l>1){
            for(int k=0;k<l;k+=2){
                auto root=[&](int j){
                    double p=2.*j/(l*r);
                    int k1=std::min(k+1,l-1);
                    return Z{{__cospi(k*p),__cospi(k1*p)},{__sinpi(k*p),__sinpi(k1*p)}};
                };
                if(scaled)tables.push_back(factors8(root));
                else for(int j=1;j<r;++j)phase.push_back(root(j));
            }
        }
        if(r==7||r==11||r==13)for(int a=0;a<r;++a)
            roots.push_back({vdupq_n_f64(__cospi(2.*a/r)),vdupq_n_f64(__sinpi(2.*a/r))});
    }
    template<int R> __attribute__((always_inline)) inline A<R> butterfly(const A<R>& a) const {
        if constexpr(R==2)return {add(a[0],a[1]),sub(a[0],a[1])};
        else if constexpr(R==3){
            auto u=add(a[1],a[2]),v=times_i(sub(a[1],a[2]));
            auto t=axpy(a[0],u,-0.5);
            return {add(a[0],u),axpy(t,v,.86602540378443864676),axpy(t,v,-.86602540378443864676)};
        }else if constexpr(R==5){
            auto u=add(a[1],a[4]),v=add(a[2],a[3]);
            auto b=times_i(sub(a[1],a[4])),d=times_i(sub(a[2],a[3]));
            auto sum=add(u,v),diff=sub(u,v);
            auto center=axpy(a[0],sum,-.25);
            auto e=axpy(center,diff,.5590169943749474241),g=axpy(center,diff,-.5590169943749474241);
            constexpr double s=.9510565162951535721,t=.6180339887498948482;
            auto w=axpy(b,d,t),z=axpy(d,b,-t);
            return {add(a[0],sum),axpy(e,w,s),axpy(g,z,-s),axpy(g,z,s),axpy(e,w,-s)};
        }else if constexpr(R==4||R==8||R==16||R==32){
            auto read=[&](int j){return a[j];};
            if constexpr(R==4)return plain<4>(read);
            if(old)return diamond_kernel<R,1>(read,0);
            return bridge<R>(read);
        }else{
            A<R> out;
            for(int k=0;k<R;++k){
                Z v=a[0];
                for(int j=1;j<R;++j)v=add(v,rotate(a[j],roots[(k*j)%R]));
                out[k]=v;
            }
            return out;
        }
    }
    template<int R> void step(const double* x,double* y,bool in,bool out) const {
        if(l==1){
            for(int j=0;j<m;j+=2){
                bool two=j+1<m;
                A<R> a;
                for(int u=0;u<R;++u)a[u]=zipload(x,n,j+m*u,in,two);
                auto z=butterfly<R>(a);
                int u=0;
                if(two)for(;u+1<R;u+=2){
                    write2(y,n,j*R+u,low(z[u],z[u+1]),out);
                    write2(y,n,(j+1)*R+u,high(z[u],z[u+1]),out);
                }
                for(;u<R;++u){
                    single(y,n,j*R+u,z[u],out,0);
                    if(two)single(y,n,(j+1)*R+u,z[u],out,1);
                }
            }
            return;
        }
        for(int j=0;j<m;++j)for(int k=0;k<l;k+=2){
            bool two=k+1<l;
            A<R> a,z;
            for(int u=0;u<R;++u)a[u]=zipload(x,n,(j+m*u)*l+k,false,two);
            if constexpr(R==8){
                if(scaled)z=scaled8([&](int i){return a[i];},tables[k/2]);
            }
            if(!scaled){
                for(int u=1;u<R;++u)a[u]=rotate(a[u],phase[(k/2)*(R-1)+u-1]);
                z=butterfly<R>(a);
            }
            for(int t=0;t<R;++t){
                auto pos=(j*R+t)*l+k;
                if(two)write2(y,n,pos,z[t],out);
                else single(y,n,pos,z[t],out,0);
            }
        }
    }
    void run(const double* x,double* y,bool in,bool out) const {
        switch(r){
#define PASS(R) case R:return step<R>(x,y,in,out)
        PASS(2);PASS(3);PASS(4);PASS(5);PASS(7);PASS(8);PASS(11);PASS(13);PASS(16);PASS(32);
#undef PASS
        default:throw std::logic_error("invalid radix");
        }
    }
};
struct Mixed final: Kernel {
    std::vector<Pass> steps;
    size_t n;bool packed;
    std::vector<double> scratch;
    Mixed(size_t n,bool packed,bool old,const std::vector<int>& radices,bool scale):
        n(n),packed(packed),scratch(radices.size()>1?2*n:0){
        int l=1;
        for(int r:radices){
            if((n/l)%r)throw std::invalid_argument("factorization mismatch");
            steps.emplace_back(int(n),l,r,old,scale);
            l*=r;
        }
        if(size_t(l)!=n)throw std::invalid_argument("incomplete factorization");
    }
    std::string label()const override{
        std::string name="CT";
        for(auto& p:steps)name+="."+std::to_string(p.r)+(p.scaled?"s":"");
        return name;
    }
    void run(const double* x,double* y) override{
        if(n==1){std::copy_n(x,2,y);return;}
        for(size_t j=0;j<steps.size();++j){
            auto z=(steps.size()-j)%2?y:scratch.data();
            steps[j].run(x,z,j==0&&packed,j+1==steps.size()&&packed);
            x=z;
        }
    }
};
}
std::unique_ptr<Kernel> mixed(size_t n,bool packed,bool old,std::vector<int> r,bool scale){
    return std::make_unique<Mixed>(n,packed,old,r,scale);
}
}
