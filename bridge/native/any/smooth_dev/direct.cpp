// Build in any/ on Apple Silicon with
// clang++ -O3 -std=c++20 -mcpu=native -ffp-contract=off smooth.cpp smooth_dev/direct.cpp -o smooth_dev/direct
#include "../smooth.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <numeric>
#include <random>
#include <vector>
using C = std::complex<long double>;
using namespace abfft::any;

// Independent roots. Reduction to [-pi, pi] and Kahan accumulation, since
// long double may be identical to double (including on Apple Silicon).
static std::vector<C> reference(const std::vector<C>& x, const std::vector<int>& bins){
    int n=int(x.size());
    std::vector<C> root(n),y;
    for(int j=0;j<n;++j)
        root[j]=std::polar(1.L,2*std::numbers::pi_v<long double>*(j<=n/2?j:j-n)/n);
    for(int k:bins){
        C s{},e{};
        for(int j=0;j<n;++j){
            auto a=x[j]*root[j*k%n]-e;
            auto t=s+a;
            e=(t-s)-a;
            s=t;
        }
        y.push_back(s);
    }
    return y;
}
int main(){
    std::mt19937_64 rng(702933);
    int sizes=0,tests=0;
    long double max_l2[2]={},max_abs[2]={};
    for(int n=1;n<=16384;++n){
        const auto modes=smooth_modes(n);
        if(!modes)continue;
        ++sizes;
        std::vector<C> x(n);
        auto draw=[&](){return std::uniform_real_distribution<double>(-1,1)(rng);};
        for(auto& z:x)z={draw(),draw()};
        std::vector<int> bins={0,1,2,3,5,n/4,n/2-1,n/2,n/2+1,n-2,n-1};
        if(n==1000 || n==1536 || n<=256){
            bins.resize(n);
            std::iota(bins.begin(),bins.end(),0);
        }else for(int i=0;i<32;++i)bins.push_back(int(rng()%n));
        auto ref=reference(x,bins);
        for(bool packed:{false,true}){
            // Avoid relying on the alignment of a newly allocated buffer.
            std::vector<double> in(2*n+2,71),out(2*n+2);
            auto re=[=](int j){return 1+(packed?2*j:j);};
            auto im=[=](int j){return 1+(packed?2*j+1:j+n);};
            for(int j=0;j<n;++j){in[re(j)]=x[j].real();in[im(j)]=x[j].imag();}
            auto prev=in;
            for(unsigned mode=0;mode<modes;++mode)for(int fresh:{0,1}){
                auto plan=fresh?smooth(n,packed,mode):smooth_old(n,packed,mode);
                if(!plan)return 1;
                std::fill(out.begin(),out.end(),std::numeric_limits<double>::quiet_NaN());
                out.front()=out.back()=71;
                plan->run(in.data()+1,out.data()+1);
                if(prev!=in || out.front()!=71 || out.back()!=71)return 2;
                long double err=0,norm=0;
                for(size_t i=0;i<bins.size();++i){
                    C a(out[re(bins[i])],out[im(bins[i])]);
                    err+=std::norm(a-ref[i]);
                    norm+=std::norm(ref[i]);
                    max_abs[fresh]=std::max(max_abs[fresh],std::abs(a-ref[i]));
                }
                if(!(err<1e-24L*norm)){
                    std::printf("%s failed, n=%d layout=%d\n",plan->label().c_str(),n,packed);
                    return 3;
                }
                max_l2[fresh]=std::max(max_l2[fresh],std::sqrt(err/norm));
                ++tests;
            }
            if(smooth(n,packed,modes) || smooth_old(n,packed,modes))return 4;
        }
    }
    std::printf("Direct DFT %d sizes, %d executions, old/new max rel L2 %.5Lg/%.5Lg, max abs %.5Lg/%.5Lg\n",
                sizes,tests,max_l2[0],max_l2[1],max_abs[0],max_abs[1]);
}
