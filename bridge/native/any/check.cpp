#include "references.hpp"
#include <iostream>
#ifdef ABFFT_AVX
#include "x86_64/avx1024.hpp"
#endif
using namespace bench;
int main(int argc,char** argv){
    try{
        size_t count=0;double worst=0,independent=0;
        for(int i=1;i<argc;++i)for(bool packed:{false,true}){
            size_t n=std::stoull(argv[i]);
            auto list=candidates(n,packed);
            auto old=candidates(n,packed,true);
            list.insert(list.end(),old.begin(),old.end());
            Data d(n,packed);
            FFTW fftw(n,packed,FFTW_ESTIMATE,d.x,d.y);
#ifdef ABFFT_AVX
            // All real coordinate impulses on the hardware, for every wide
            // 1024-point decomposition. Include both real and imaginary axes.
            if(n==1024){
                std::vector<Plan> plans;
                for(auto& r:list)
                    if(r.name.starts_with("AVX"))plans.push_back(make_plan(r));
                if(plans.empty())throw std::runtime_error("missing AVX plans");
                plans.push_back(tuned_x86(n,packed));
                for(size_t j=0;j<2*n;++j){
                    std::fill(d.saved.begin(),d.saved.end(),0.);
                    d.saved[j]=1;
                    std::copy(d.saved.begin(),d.saved.end(),d.x);
                    fftw.run(d.x,d.y);
                    d.unchanged();
                    std::copy_n(d.y,2*n,d.ref.begin());
                    for(auto& plan:plans){
                        worst=std::max(worst,d.check(*plan));
                        ++count;
                    }
                }
                std::cout<<(packed?"interleaved":"split")<<" AVX1024 basis checks "<<2*n*plans.size()<<"\n";
            }
#endif
            for(bool impulse:{false,true}){
                d.input(fftw,83273+n,impulse);
                independent=std::max(independent,d.direct());
#ifdef ABFFT_AVX
                if(n==1024||n==65536){
                    auto kernel=tuned_x86(n,packed);
                    worst=std::max(worst,d.check(*kernel));
                    ++count;
                }
#endif
                for(auto& r:list){
                    auto plan=make_plan(r);
                    worst=std::max(worst,d.check(*plan));
                    ++count;
                }
            }
        }
        std::cout<<"plan/input checks "<<count<<", max rel L2 vs FFTW "<<worst
                 <<", FFTW vs compensated DFT "<<independent<<"\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
