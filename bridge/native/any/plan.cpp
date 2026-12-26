#include "plan.hpp"
#ifdef ABFFT_AVX
#include "x86_64/avx1024.hpp"
#endif
#include "power.hpp"
#include "smooth.hpp"
#include "generic.hpp"
#ifndef ABFFT_NO_ODD
#include "odd_dev/odd.hpp"
#endif
#include "../fft.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <numeric>
#include <set>

namespace abfft::any {
namespace {
using C=std::complex<double>;
using Plan=std::unique_ptr<Kernel>;
constexpr size_t limit=std::numeric_limits<int>::max()/2;
void validate(size_t n){
    if(!n||n>limit)throw std::length_error("N is outside the signed SIMD indexing range");
}
C phase(size_t j,size_t period){
    const double a=2.*(j%period)/period;
    return {__cospi(a),__sinpi(a)};
}
C read(const double* x,size_t n,size_t j,bool packed){
    return packed?C(x[2*j],x[2*j+1]):C(x[j],x[n+j]);
}
void put(double* x,size_t n,size_t j,bool packed,C v){
    if(packed){x[2*j]=v.real();x[2*j+1]=v.imag();}
    else{x[j]=v.real();x[n+j]=v.imag();}
}
template<class T> struct Prior final:Kernel{
    T impl; size_t n; bool packed;
    Prior(size_t len,bool p):n(len),packed(p){}
    void run(const double* x,double* y)override{
        if(packed)impl.transform_interleaved(x,y);
        else impl.transform(x,x+n,y,y+n);
    }
    std::string label()const override{return "fixed"+std::to_string(n);}
};
struct Diamond64k final:Kernel{
    static constexpr int n=65536;
    bridge65536::Plan<1,16,32,16,8,16,64,11,2,16,true,8,false,false,6,true,4> impl;
    std::vector<double> buf;
    explicit Diamond64k(bool packed):buf(packed?4*n:0){}
    void run(const double* x,double* y)override{
        if(buf.empty()){impl.apply(x,x+n,y,y+n);return;}
        auto a=buf.data(),b=a+2*n;
        for(int i=0;i<n;i+=2)tiled::store(a,a+n,i,interleaved::load<tiled::Z>(x,i));
        impl.apply(a,a+n,b,b+n);
        for(int i=0;i<n;i+=2)interleaved::store(y,i,tiled::load(b,b+n,i));
    }
    std::string label()const override{return "Diamond4-65536";}
};
bool bounded_factors(size_t n){
    if(!n)return false;
    for(int p:{2,3,5,7,11,13})while(n%p==0)n/=p;
    return n==1;
}
std::vector<int> factors(size_t n,unsigned mode){
    std::vector<int> f;
    for(int p:{32,16,8,4,2,3,5,7,11,13}){
        if((p==32 && !(mode&1))||(p==16&&(mode&2))||(p==8&&(mode&8)))continue;
        while(n%p==0){f.push_back(p);n/=p;}
    }
    if(n!=1)throw std::logic_error("unfactored length");
    if(mode&4)std::reverse(f.begin(),f.end());
    return f;
}
bool prime(size_t n){
    if(n<2)return false;
    for(size_t i=2;i*i<=n;++i)if(n%i==0)return false;
    return true;
}
// Choose the permutation of nonzero input indices for Rader's DFT.
size_t generator(size_t n){
    auto powmod=[&](size_t a,size_t e){
        size_t r=1;
        for(;e;e>>=1,a=(a*a)%n)if(e&1)r=r*a%n;
        return r;
    };
    for(size_t a=2;a<n;++a){
        bool ok=true;
        for(size_t p:{2,3,5,7,11,13})if((n-1)%p==0&&powmod(a,(n-1)/p)==1)ok=false;
        if(ok)return a;
    }
    throw std::logic_error("Rader permutation failed");
}
size_t smooth_ceiling(size_t n){
    size_t best=std::bit_ceil(n);
    for(size_t a=1;a<best;a*=5)for(size_t b=a;b<best;b*=3){
        size_t c=b;
        while(c<n)c*=2;
        best=std::min(best,c);
    }
    return best;
}

// The convolution uses two positive transforms. The precomputed filter
// includes 1/m. Negating the imaginary parts implements the inverse.
struct Convolution final:Kernel{
    Plan fft;
    size_t n,m;
    bool packed,rader;
    std::vector<size_t> perm;
    std::vector<C> chirp,filter;
    std::vector<double> a,b;
    Convolution(size_t n,bool packed,size_t m,Plan inner)
      :fft(std::move(inner)),n(n),m(m),packed(packed),rader(m==n-1),
       perm(rader?m:0),chirp(rader?0:n),filter(m),a(2*m),b(2*m){
        if(rader){
            const size_t g=generator(n);
            size_t k=1;
            for(size_t i=0;i<m;++i){
                perm[i]=k;
                put(a.data(),m,i,false,phase(k,n));
                k=k*g%n;
            }
        }else{
            for(size_t i=0;i<n;++i){
                chirp[i]=phase(i*i,2*n);
                put(a.data(),m,i,false,std::conj(chirp[i]));
                if(i)put(a.data(),m,m-i,false,std::conj(chirp[i]));
            }
        }
        fft->run(a.data(),b.data());
        for(size_t i=0;i<m;++i)filter[i]=read(b.data(),m,i,false)/double(m);
    }
    std::string label()const override{
        return std::string(rader?"Rader":"Bluestein")+std::to_string(m)+"-"+fft->label();
    }
    void run(const double* x,double* y)override{
        C x0=read(x,n,0,packed);
        if(rader){
            for(size_t i=0;i<m;++i)put(a.data(),m,i,false,read(x,n,perm[i?m-i:0],packed));
        }else{
            for(size_t i=0;i<n;++i)put(a.data(),m,i,false,chirp[i]*read(x,n,i,packed));
            std::fill(a.data()+n,a.data()+m,0.);
            std::fill(a.data()+m+n,a.data()+2*m,0.);
        }
        fft->run(a.data(),b.data());
        if(rader)put(y,n,0,packed,x0+read(b.data(),m,0,false));
        size_t i=0;
        for(;i+1<m;i+=2){
            auto z=tiled::load(b.data(),b.data()+m,int(i));
            auto h=interleaved::load<tiled::Z>(reinterpret_cast<const double*>(filter.data()),int(i));
            auto w=tiled::rotate(z,h);
            tiled::store(a.data(),a.data()+m,int(i),{w.r,-w.i});
        }
        if(i<m)put(a.data(),m,i,false,std::conj(read(b.data(),m,i,false)*filter[i]));
        fft->run(a.data(),b.data());
        if(rader){
            for(size_t j=0;j<m;++j)put(y,n,perm[j],packed,x0+C(b[j],-b[j+m]));
        }else{
            for(size_t j=0;j<n;++j)put(y,n,j,packed,chirp[j]*C(b[j],-b[j+m]));
        }
    }
};

struct Option {size_t m; int family; unsigned mode; std::string name;};
std::vector<Option> menu(size_t n,bool old,bool wide=true){
    validate(n);
    std::vector<Option> options;
    std::set<std::string> unique;
    const bool simple=bounded_factors(n);
    auto core=[&](size_t m){
        if(m>limit)return;
        std::string pre=simple?"":(n-1==m?"Rader":"Bluestein")+std::to_string(m)+"-";
        auto add=[&](int family,unsigned mode,std::string desc){
            if(unique.insert(pre+desc).second)options.push_back({m,family,mode,pre+desc});
        };
#ifdef ABFFT_AVX
        if(wide&&!old)for(unsigned j=0;j<avx_modes(m);++j)
            add(6,j,"AVX"+std::to_string(j));
#endif
        if(old&&m==65536)add(4,0,"Diamond4-65536");
        if(!old&&(m==1024||m==65536))add(3,0,"fixed"+std::to_string(m));
        for(unsigned k=0;k<power_modes(m);++k)add(1,k,"power"+std::to_string(k));
        for(unsigned k=0;k<smooth_modes(m);++k)add(2,k,"smooth"+std::to_string(k));
        for(unsigned j=0;j<32;++j){
            size_t l=1;
            std::string name="CT";
            for(auto r:factors(m,j)){
                bool scaled=!old&&!(j&16)&&l>1&&std::has_single_bit(l)&&r==8;
                name+="."+std::to_string(r)+(scaled?"s":"");
                l*=r;
            }
            add(0,j,name);
        }
    };
    if(simple)core(n);
    else{
        if(bounded_factors(n-1)&&prime(n))core(n-1);
        const auto target=2*n-1;
        core(std::bit_ceil(target));
        core(smooth_ceiling(target));
    }
    if(options.empty())throw std::length_error("convolution exceeds index range");
    // Interleave FFT lengths in the search order.
    if(!simple){
        std::vector<size_t> lengths;
        std::vector<Option> ordered;
        for(auto& o:options)if(std::find(lengths.begin(),lengths.end(),o.m)==lengths.end())lengths.push_back(o.m);
        std::vector<size_t> pos(lengths.size());
        while(ordered.size()<options.size()){
            for(size_t i=0;i<pos.size();++i){
                auto& k=pos[i];
                while(k<options.size()&&options[k].m!=lengths[i])++k;
                if(k<options.size())ordered.push_back(options[k++]);
            }
        }
        options=std::move(ordered);
    }
#ifndef ABFFT_NO_ODD
    // Keep the frozen generic/convolution paths after both coprime orders.
    if(!old)for(unsigned i=odd_modes(n);i>0;--i)
        options.insert(options.begin(),Option{n,5,i-1,"PFA"+std::to_string(i-1)});
#endif
    return options;
}
}
std::vector<Recipe> candidates(size_t n,bool packed,bool legacy){
    std::vector<Recipe> a;
    for(auto& o:menu(n,legacy))a.push_back({n,packed,legacy,unsigned(a.size()),o.name});
    return a;
}
static Plan create(size_t n,bool packed,bool old,unsigned code,bool wide){
    auto option=menu(n,old,wide).at(code);
    size_t m=option.m;
    bool fmt=m==n&&packed;
    Plan p;
    switch(option.family){
#ifndef ABFFT_NO_ODD
        case 5:p=odd(n,fmt,option.mode);break;
#endif
#ifdef ABFFT_AVX
        case 6:p=avx_plan(m,fmt,option.mode);break;
#endif
        case 4:p=std::make_unique<Diamond64k>(fmt);break;
        case 3:if(m==1024)p=std::make_unique<Prior<FFT1024>>(m,fmt);
               else p=std::make_unique<Prior<FFT65536>>(m,fmt);
               break;
        case 1:p=old?power_old(m,fmt,option.mode):power(m,fmt,option.mode);break;
        case 2:p=old?smooth_old(m,fmt,option.mode):smooth(m,fmt,option.mode);break;
        default:p=mixed(m,fmt,old,factors(m,option.mode),!(option.mode&16));
    }
    if(!p)throw std::logic_error("candidate unavailable");
    if(m==n)return p;
    return std::make_unique<Convolution>(n,packed,m,std::move(p));
}
std::unique_ptr<Kernel> make_plan(size_t n,bool packed,bool old,unsigned code){
    return create(n,packed,old,code,true);
}
std::unique_ptr<Kernel> narrow_plan(size_t n,bool packed,unsigned code){
    return create(n,packed,false,code,false);
}
std::unique_ptr<Kernel> make_plan(const Recipe& recipe){
    return make_plan(recipe.n,recipe.packed,recipe.legacy,recipe.code);
}
}
