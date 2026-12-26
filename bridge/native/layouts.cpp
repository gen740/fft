// Check both public APIs. With -DWITH_FFTW, also benchmark matching layouts.
#include "fft.hpp"
#include <algorithm>
#include <chrono>
#include <complex>
#include <cstdio>
#include <cstring>
#include <memory>
#include <random>
#include <stdexcept>
#ifdef WITH_FFTW
#include <fftw3.h>
#include <pthread.h>
#endif

using Complex = std::complex<double>;
using Clock = std::chrono::steady_clock;
template<int N> struct alignas(128) Buffers {
    alignas(128) Complex in[N], out[N], original[N];
    alignas(128) double x[2*N], y[2*N], tmpin[2*N], tmpout[2*N];
};

template<int N, class Plan>
void experiment(unsigned seed, int rounds) {
    auto f = std::make_unique<Plan>();
    auto b = std::make_unique<Buffers<N>>();
    std::mt19937_64 rng(seed);
    auto split = [&]{f->transform(b->x,b->x+N,b->y,b->y+N);};
    auto packed = [&]{f->transform(b->in,b->out);};
    auto converted = [&]{
        auto* src = reinterpret_cast<const double*>(b->in);
        auto* dst = reinterpret_cast<double*>(b->out);
        for(int j=0;j<N;j+=2){
            const auto v=vld2q_f64(src+2*j);
            vst1q_f64(b->tmpin+j,v.val[0]);
            vst1q_f64(b->tmpin+N+j,v.val[1]);
        }
        f->transform(b->tmpin,b->tmpin+N,b->tmpout,b->tmpout+N);
        for(int j=0;j<N;j+=2){
            const float64x2x2_t v={{vld1q_f64(b->tmpout+j),vld1q_f64(b->tmpout+N+j)}};
            vst2q_f64(dst+2*j,v);
        }
    };
#ifdef WITH_FFTW
    constexpr auto flags=FFTW_PATIENT | FFTW_PRESERVE_INPUT;
    fftw_iodim dim{N,1,1};
    auto s=fftw_plan_guru_split_dft(1,&dim,0,nullptr,b->x+N,b->x,b->y+N,b->y,flags);
    auto a=fftw_plan_dft_1d(N,reinterpret_cast<fftw_complex*>(b->in),
                            reinterpret_cast<fftw_complex*>(b->out),FFTW_BACKWARD,flags);
    if(!s||!a)throw std::runtime_error("FFTW planner failed");
#endif
    auto check_input=[&]{
        for(int j=0;j<N;++j)if(b->in[j]!=b->original[j] ||
            Complex(b->x[j],b->x[N+j])!=b->original[j])throw std::runtime_error("input changed");
    };
    double worst=0;
    // All real-coordinate basis columns at 1024, boundary and interior columns at 65536.
    constexpr int basis=N==1024?2*N:20;
    for(int v=0;v<basis+3;++v){
        const int k=N==1024?v/2:(v<8?((v/2<2?0:N-2)+(v/2)%2):int((v/2)*7193%N));
        for(int j=0;j<N;++j){
            std::uniform_real_distribution<double> d(-1.,1.);
            Complex z=v>=basis?Complex(d(rng),d(rng)):
                       (j!=k?Complex{}:(v%2?Complex(0,1):Complex(1,0)));
            b->original[j]=b->in[j]=z;
            b->x[j]=z.real(); b->x[N+j]=z.imag();
            b->out[j]={NAN,NAN};
        }
        split(); packed(); check_input();
        auto same=[&]{
            for(int j=0;j<N;++j)if(b->out[j]!=Complex(b->y[j],b->y[N+j]))
                throw std::runtime_error("layout mismatch");
        };
        same();
        if(v>=basis){
            converted(); check_input(); same();
#ifdef WITH_FFTW
            fftw_execute(a); check_input();
            double err=0, norm=0;
            for(int j=0;j<N;++j){
                err+=std::norm(b->out[j]-Complex(b->y[j],b->y[N+j]));
                norm+=std::norm(b->out[j]);
            }
            if(!(err<1e-24*norm))throw std::runtime_error("interleaved reference");
            worst=std::max(worst,std::sqrt(err/norm));
            packed(); fftw_execute(s); check_input();
            err=0;
            for(int j=0;j<N;++j)err+=std::norm(b->out[j]-Complex(b->y[j],b->y[N+j]));
            if(!(err<1e-24*norm))throw std::runtime_error("split reference");
            worst=std::max(worst,std::sqrt(err/norm));
#endif
        }
    }
    std::fprintf(stderr,"N=%d: layouts agree on %d basis inputs and 3 random vectors\n",N,basis);
#ifdef WITH_FFTW
    auto call=[&](int method){
        switch(method){
            case 0:split();break;
            case 1:fftw_execute(s);break;
            case 2:packed();break;
            case 3:fftw_execute(a);break;
            case 4:converted();break;
        }
    };
    const char* names[]={"fft_split","fftw_split","fft_interleaved","fftw_interleaved","fft_convert"};
    int order[]={0,1,2,3,4};
    // Equal iteration counts within a size. Exclude setup and checks.
    constexpr int loops=N==1024?4096:24;
    for(int r=0;r<rounds;++r){
        std::shuffle(order,order+5,rng);
        int slot=0;
        for(auto j:order){
            call(j);
            const auto begin=Clock::now();
            for(int k=0;k<loops;++k)call(j);
            double ns=std::chrono::duration<double,std::nano>(Clock::now()-begin).count()/loops;
            check_input();
            std::printf("%d,%u,%d,%d,%s,%d,%.6f,%.10g\n",N,seed,r,slot++,names[j],loops,ns,worst);
        }
    }
    fftw_destroy_plan(s);fftw_destroy_plan(a);
#else
    (void)rounds; (void)worst;
#endif
}
int main(int argc,char** argv) {
    auto seed=argc>1?std::stoul(argv[1]):823117u;
    auto rounds=argc>2?std::stoi(argv[2]):17;
#ifdef WITH_FFTW
    if(pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE,0))return 1;
    std::fprintf(stderr,"%s / %s\n",fftw_version,fftw_cc);
#endif
    experiment<1024,abfft::FFT1024>(seed,rounds);
    experiment<65536,abfft::FFT65536>(seed,rounds);
}
