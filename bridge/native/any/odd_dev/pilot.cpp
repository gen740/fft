#include "odd.hpp"
#include "../references.hpp"
#include <chrono>
#include <iostream>
#include <pthread.h>
using namespace bench;
int main(int argc,char** argv){
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0);
    int checked=0;
    double error=0,direct=0;
    for(int n=3;n<=961;++n)if(odd_modes(n)){
        if(argc>1&&std::none_of(argv+1,argv+argc,[&](auto a){return std::stoi(a)==n;}))continue;
        for(bool packed:{false,true}){
            Data d(n,packed);
            FFTW fftw(n,packed,argc==1?FFTW_ESTIMATE:FFTW_MEASURE,d.x,d.y);
            std::vector<Plan> plans;
            for(unsigned i=0;i<odd_modes(n);++i)
                plans.push_back(odd(n,packed,i));
            for(bool impulse:{true,false}){
                d.input(fftw,1837+n,impulse);
                direct=std::max(direct,d.direct());
                for(auto& plan:plans){
                    error=std::max(error,d.check(*plan));
                    ++checked;
                }
            }
            if(argc==1)continue;
            std::vector<Kernel*> cases{&fftw};
            for(auto& plan:plans)cases.push_back(plan.get());
            std::mt19937 gen(783);
            std::vector<int> order(cases.size());
            std::iota(order.begin(),order.end(),0);
            std::vector<std::vector<double>> values(cases.size());
            for(int r=0;r<9;++r){
                std::shuffle(order.begin(),order.end(),gen);
                for(int p:order){
                    auto f=cases[p];
                    int loops=std::max(200,500000/n);
                    f->run(d.x,d.y);
                    auto start=std::chrono::steady_clock::now();
                    for(int i=0;i<loops;++i)f->run(d.x,d.y);
                    auto stop=std::chrono::steady_clock::now();
                    values[p].push_back(std::chrono::duration<double,std::nano>(stop-start).count()/loops);
                    d.unchanged();
                }
            }
            for(int p:order){
                auto& v=values[p];std::sort(v.begin(),v.end());
                std::cout<<n<<','<<(packed?"interleaved":"split")<<','<<cases[p]->label()<<','<<v[4]<<'\n';
            }
        }
    }
    std::cerr<<"checks="<<checked<<" max_l2="<<error<<" fftw_direct="<<direct<<'\n';
}
