// Narrow two-double adapter for the existing FFT codelets. Selected only by
// the Linux x86-64 build with -I .../x86_64. No generic NEON emulation.
#pragma once
#include <immintrin.h>
#include <cmath>
#include <numbers>
#ifndef __FMA__
#error These FFT kernels require x86 FMA3
#endif
using float64x2_t=__m128d;
struct float64x2x2_t{__m128d val[2];};
static inline __m128d vld1q_f64(const double* p){return _mm_loadu_pd(p);}
static inline void vst1q_f64(double* p,__m128d x){_mm_storeu_pd(p,x);}
static inline __m128d vdupq_n_f64(double v){return _mm_set1_pd(v);}
static inline __m128d vzip1q_f64(__m128d a,__m128d b){return _mm_unpacklo_pd(a,b);}
static inline __m128d vzip2q_f64(__m128d a,__m128d b){return _mm_unpackhi_pd(a,b);}
static inline float64x2x2_t vld2q_f64(const double* p){
    auto x=_mm_loadu_pd(p),y=_mm_loadu_pd(p+2);
    return {{_mm_unpacklo_pd(x,y),_mm_unpackhi_pd(x,y)}};
}
static inline void vst2q_f64(double* p,float64x2x2_t t){
    _mm_storeu_pd(p,_mm_unpacklo_pd(t.val[0],t.val[1]));
    _mm_storeu_pd(p+2,_mm_unpackhi_pd(t.val[0],t.val[1]));
}
static inline __m128d vextq_f64(__m128d x,__m128d y,int i){return i?_mm_shuffle_pd(x,y,1):x;}
static inline __m128d vfmaq_f64(__m128d a,__m128d b,__m128d c){return _mm_fmadd_pd(b,c,a);}
static inline __m128d vfmsq_f64(__m128d a,__m128d b,__m128d c){return _mm_fnmadd_pd(b,c,a);}
static inline __m128d vfmaq_n_f64(__m128d a,__m128d b,double c){return _mm_fmadd_pd(b,_mm_set1_pd(c),a);}
static inline __m128d vfmsq_n_f64(__m128d a,__m128d b,double c){return _mm_fnmadd_pd(b,_mm_set1_pd(c),a);}
// Reduce before multiplying by pi, so integral and half-integral phases
// have exact zeros. Keep the direct DFT's trig implementation separate.
static inline double fft_phase(double x,int offset){
    const double k=std::nearbyint(2*x);
    const double d=(x-k*.5)*std::numbers::pi;
    switch((static_cast<int>(k)+offset)&3){
        case 0:return std::sin(d);
        case 1:return std::cos(d);
        case 2:return -std::sin(d);
        default:return -std::cos(d);
    }
}
#define __cospi(x) fft_phase((x),1)
#define __sinpi(x) fft_phase((x),0)
