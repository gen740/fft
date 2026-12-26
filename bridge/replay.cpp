#include <Accelerate/Accelerate.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <numeric>
#include <random>
#include <vector>

using Vec=std::vector<double>;
struct Op {int x,y;double c;};
struct Trace {
    unsigned n;
    std::vector<Op> ops;
    std::vector<unsigned> out;
    Vec memory;
    explicit Trace(const char* path){
        std::ifstream f(path,std::ios::binary);
        unsigned q;
        f.read((char*)&n,4);f.read((char*)&q,4);
        assert(n<=65536 && q<=3000000 && sizeof(Op)==16);
        ops.resize(q);out.resize(2*n);memory.resize(2*n+1+q);
        f.read((char*)ops.data(),q*sizeof(Op));
        f.read((char*)out.data(),8*n);
        assert(f && f.peek()==EOF);
    }
    __attribute__((noinline)) void eval(const Vec& src, Vec& dst){
        auto x=memory.data();
        std::copy(src.begin(),src.end(),x+1);
        unsigned i=2*n;
        for(auto [a,b,c]:ops){
            auto v=a<0?-x[-a]:x[a];
            x[++i]=std::fma(c,x[b],v);
        }
        for(unsigned k=0;k<2*n;k++)dst[k]=x[out[k]];
    }
};

double rel(const Vec& a,const Vec& b){
    double d=0,w=0;
    for(unsigned i=0;i<a.size();i++){
        d+=(a[i]-b[i])*(a[i]-b[i]);
        w+=b[i]*b[i];
    }
    return std::sqrt(d/w);
}

struct Kahan {
    double s=0,r=0;
    void add(double v){
        auto a=v-r,b=s+a;
        r=(b-s)-a;
        s=b;
    }
};
int main(int argc,char** argv){
    assert(argc==3);
    Trace t[2]={Trace(argv[1]),Trace(argv[2])};
    unsigned n=t[0].n;
    assert(n==t[1].n);
    auto m=unsigned(std::log2(n));
    auto vd=vDSP_create_fftsetupD(m,kFFTRadix2);
    assert(vd);
    Vec x(2*n),out(2*n),ref(2*n),dsp(2*n),split(2*n);
    Vec real(n),imag(n);
    for(unsigned k=0;k<n;++k){
        real[k]=__cospi(2.*k/n);imag[k]=__sinpi(2.*k/n);
    }
    std::mt19937_64 rng(n+47692);
    std::array cases{"impulse","alternating","dc","cos1","tone1","tone2","random1","random2","random3","random4"};
    std::array names{"tree","bridge"};
    for(unsigned h=0;h<cases.size();++h){
        std::fill(x.begin(),x.end(),0.);
        for(unsigned j=0;j<n;++j){
            if(!h)x[2*j]=(j==n-1);
            else if(h==1)x[2*j]=(j&1)?1.:-1.;
            else if(h==2)x[2*j]=1.;
            else if(h<6){
                unsigned k=(h==5?2*j:j)%n;
                x[2*j]=real[k];
                if(h>3)x[2*j+1]=-imag[k];
            }else{
                x[2*j]=std::uniform_real_distribution<double>(-1,1)(rng);
                x[2*j+1]=std::uniform_real_distribution<double>(-1,1)(rng);
            }
            split[j]=x[2*j];split[n+j]=x[2*j+1];
        }
        DSPDoubleSplitComplex a{split.data(),split.data()+n},b{dsp.data(),dsp.data()+n};
        vDSP_fft_zopD(vd,&a,1,&b,1,m,FFT_INVERSE);
        for(unsigned j=0;j<n;++j){ref[2*j]=dsp[j];ref[2*j+1]=dsp[n+j];}
        std::vector<unsigned> bins;
        if(n<=1024){
            bins.resize(n);
            std::iota(bins.begin(),bins.end(),0);
        }else{
            for(unsigned j=0;j<8;j++)for(unsigned k:{0u,1u,2u,3u,n/8-1})bins.push_back(j*n/8+k);
        }
        Vec direct;
        for(unsigned k:bins){
            Kahan u,v;
            for(unsigned j=0;j<n;++j){
                auto l=(j*k)&(n-1);
                u.add(x[2*j]*real[l]-x[2*j+1]*imag[l]);
                v.add(x[2*j]*imag[l]+x[2*j+1]*real[l]);
            }
            direct.push_back(u.s);direct.push_back(v.s);
        }
        for(unsigned z=0;z<2;++z){
            t[z].eval(x,out);
            Vec got;
            double peak=0;
            for(unsigned k:bins){
                got.push_back(out[2*k]);got.push_back(out[2*k+1]);
            }
            for(unsigned j=0;j<direct.size();++j)peak=std::max(peak,std::abs(got[j]-direct[j]));
            auto energy=std::sqrt(n*std::inner_product(x.begin(),x.end(),x.begin(),0.));
            double err=rel(out,ref);
            assert(std::isfinite(err)&&err<1e-8);
            std::printf("accuracy,%u,%s,%s,%.10g,%zu,%.10g,%.10g\n",n,cases[h],names[z],err,bins.size(),peak/energy,n<=1024?rel(got,direct):-1.);
        }
    }
    for(unsigned j=0;j<21;++j){
        unsigned first=rng()%2;
        for(unsigned k=0;k<2;++k){
            unsigned z=first^k;
            unsigned loops=n<=1024?100:2;
            auto start=std::chrono::steady_clock::now();
            for(unsigned r=0;r<loops;++r)t[z].eval(x,out);
            auto dt=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count();
            assert(rel(out,ref)<1e-8);
            std::printf("timing,%u,%u,%s,%u,%u,%.3f\n",n,j,names[z],k,loops,dt/loops);
        }
    }
    vDSP_destroy_fftsetupD(vd);
}
