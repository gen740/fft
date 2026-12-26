#include "../power.hpp"
#include <fftw3.h>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <functional>
#include <numeric>
#include <pthread.h>
#include <random>
#include <vector>
using namespace abfft::any;
using Clock=std::chrono::steady_clock;
struct Impl {
    std::string name;
    std::function<void()> go;
    std::vector<double> times;
};
int main(int argc,char** argv){
    if(pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0))return 1;
    std::mt19937_64 rng(83805);
    puts("n,packed,plan,median_ns,max_relative_error");
    for(int n=32;n<=32768;n*=2)for(int packed=0;packed<=1;++packed){
        unsigned nf=power_modes(n);
        fftw_iodim d{n,1,1};
        auto x=fftw_alloc_real(2*n),y=fftw_alloc_real(2*n);
        auto flags=FFTW_PRESERVE_INPUT|(argc>1?FFTW_MEASURE:FFTW_ESTIMATE);
        auto plan=packed?fftw_plan_dft_1d(n,(fftw_complex*)x,(fftw_complex*)y,FFTW_BACKWARD,flags)
                       :fftw_plan_guru_split_dft(1,&d,0,nullptr,x+n,x,y+n,y,flags);
        if(!plan)return 2;
        std::vector<Impl> test={{"fftw",[=]{fftw_execute(plan);},{}}};
        std::vector<std::unique_ptr<Kernel>> plans;
        for(unsigned i=0;i<2*nf;++i){
            plans.push_back(i>=nf?power_old(n,packed,i-nf):power(n,packed,i));
            test.push_back({plans[i]->label(),[&,i]{plans[i]->run(x,y);},{}});
        }
        auto re=[&](int j){return packed?2*j:j;};
        auto im=[&](int j){return packed?2*j+1:n+j;};
        double worst=0;
        for(int trial=0;trial<3;++trial){
            for(int j=0;j<2*n;++j)x[j]=!trial?0.:std::uniform_real_distribution<double>(-1.,1.)(rng);
            if(!trial)x[im(n-1)]=1;
            std::vector<double> save(x,x+2*n);
            fftw_execute(plan);
            std::vector<double> gold(y,y+2*n);
            int count=(n<=512||!trial)?n:16;
            for(int bin=0;bin<count;++bin){
                int k=count==n?bin:(rng()%(n/count)+bin*(n/count));
                double a=0,b=0,dr=0,di=0;
                for(int j=!trial?n-1:0;j<n;++j){
                    double theta=2.*((j*k)&(n-1))/n,c=__cospi(theta),s=__sinpi(theta);
                    double u=(x[re(j)]*c-x[im(j)]*s)-dr,v=(x[im(j)]*c+x[re(j)]*s)-di;
                    dr=(a+u-a)-u;di=(b+v-b)-v;a+=u;b+=v;
                }
                gold[re(k)]=a;gold[im(k)]=b;
            }
            for(auto& p:test){
                std::fill_n(y,2*n,NAN);p.go();
                if(!std::equal(save.begin(),save.end(),x))return 3;
                double err=0,tot=0;
                for(int j=0;j<2*n;++j){
                    double v=y[j]-gold[j];err+=v*v;tot+=gold[j]*gold[j];
                }
                if(!(err<1e-24*tot)){
                    fprintf(stderr,"bad n=%d packed=%d plan=%s trial=%d err=%g\n",n,packed,p.name.c_str(),trial,sqrt(err/tot));
                    return 4;
                }
                worst=std::max(worst,sqrt(err/tot));
            }
        }
        std::vector<unsigned> order(test.size());
        std::iota(order.begin(),order.end(),0);
        for(int r=0;r<3;++r){
            std::shuffle(order.begin(),order.end(),rng);
            for(auto j:order){
                auto& p=test[j];
                p.go();auto t=Clock::now();
                int loops=std::max(6,131072/n);
                for(int k=0;k<loops;++k)p.go();
                p.times.push_back(std::chrono::duration<double,std::nano>(Clock::now()-t).count()/loops);
            }
        }
        for(auto& p:test){
            std::sort(p.times.begin(),p.times.end());
            printf("%d,%d,%s,%.4f,%.6g\n",n,packed,p.name.c_str(),p.times[1],worst);
        }
        fflush(stdout);fftw_destroy_plan(plan);fftw_free(x);fftw_free(y);
    }
}
