#include "avx1024.hpp"
#include <array>
#include <bit>
#include <stdexcept>
#include <vector>
#include <cmath>
#include <immintrin.h>
#include <numbers>
#include <utility>

#if !defined(__AVX2__) || !defined(__FMA__)
#error "Build avx1024.cpp with -mavx2 -mfma on an AVX2/FMA machine"
#endif

namespace abfft::any {
namespace {
using V = __m256d;
struct Z { V r, i; };
template<int N> using A = std::array<Z, N>;

// Use the generated scaled8 DAG unchanged. The first argument of the
// generator's fused operations is the accumulator.
inline V vdupq_n_f64(double c) { return _mm256_set1_pd(c); }
inline V vfmaq_f64(V a, V b, V c) { return _mm256_fmadd_pd(b, c, a); }
inline V vfmsq_f64(V a, V b, V c) { return _mm256_fnmadd_pd(b, c, a); }
inline V vfmaq_n_f64(V a, V b, double c) { return vfmaq_f64(a, b, vdupq_n_f64(c)); }
inline V vfmsq_n_f64(V a, V b, double c) { return vfmsq_f64(a, b, vdupq_n_f64(c)); }
#include "../../tiled/kernels.hpp"

inline Z add(Z a, Z b) { return {a.r + b.r, a.i + b.i}; }
inline Z sub(Z a, Z b) { return {a.r - b.r, a.i - b.i}; }

// Same radix-4 and split-radix butterflies as tiled::plain<16>.
template<int K> inline Z phase16(Z x) {
    if constexpr (K == 0) return x;
    else if constexpr (K >= 4) {
        auto y = phase16<K-4>(x);
        return {-y.i, y.r};
    } else if constexpr (K == 2) {
        constexpr double t = 0x1.6a09e667f3bcdp-1;
        return {(x.r - x.i)*t, (x.r + x.i)*t};
    } else {
        constexpr double c = 0.923879532511286756, s = 0.382683432365089772;
        V re = vdupq_n_f64(K == 1 ? c : s), im = vdupq_n_f64(K == 1 ? s : c);
        return {vfmsq_f64(x.r*re, x.i, im), vfmaq_f64(x.i*re, x.r, im)};
    }
}

template<int Step=4, class Read> inline A<4> four(const Read& read, int j) {
    auto a = read(j), b = read(j+Step), c = read(j+2*Step), d = read(j+3*Step);
    auto p = add(a,c), q = add(b,d), u = sub(a,c), v = sub(b,d);
    return {add(p,q), Z{u.r-v.i,u.i+v.r}, sub(p,q), Z{u.r+v.i,u.i-v.r}};
}

template<class Read>
__attribute__((always_inline)) inline A<16> plain16(const Read& read) {
    auto a = four(read,0), b = four(read,1), c = four(read,2), d = four(read,3);
    A<16> y;
    auto join = [&]<int K>() {
        auto w = phase16<2*K>(c[K]);
        auto e = add(a[K], w), h = sub(a[K], w);
        auto t = phase16<K>(b[K]), u = phase16<3*K>(d[K]);
        auto p = add(t,u), q = sub(t,u);
        y[K] = add(e,p);
        y[K+8] = sub(e,p);
        y[K+4] = {h.r-q.i,h.i+q.r};
        y[K+12] = {h.r+q.i,h.i-q.r};
    };
    [&]<size_t... K>(std::index_sequence<K...>) {
        (join.template operator()<K>(), ...);
    }(std::make_index_sequence<4>{});
    return y;
}

// Packed I/O uses the natural order of lane-local unpack (0,2,1,3).
// Bake this permutation into the transpose and twiddles, saving a
// cross-lane shuffle on every input and output vector.
template<bool Packed> struct Layout {
    static constexpr int lane(int j) { return Packed && (j==1 || j==2) ? 3-j : j; }
    static inline Z load(const double* x, int j, int n=1024) {
        if constexpr (Packed) {
            V a = _mm256_loadu_pd(x+2*j), b = _mm256_loadu_pd(x+2*j+4);
            return {_mm256_unpacklo_pd(a,b), _mm256_unpackhi_pd(a,b)};
        } else return {_mm256_loadu_pd(x+j), _mm256_loadu_pd(x+n+j)};
    }
    static inline void store(double* x, int j, Z y, int n=1024) {
        if constexpr (Packed) {
            _mm256_storeu_pd(x+2*j, _mm256_unpacklo_pd(y.r,y.i));
            _mm256_storeu_pd(x+2*j+4, _mm256_unpackhi_pd(y.r,y.i));
        } else {
            _mm256_storeu_pd(x+j, y.r);
            _mm256_storeu_pd(x+n+j, y.i);
        }
    }

    // Transpose four vectors of p indices to four vectors of s indices.
    template<V Z::*part, class Sink>
    static inline void transpose(const Sink& sink, const Z* y) {
        V a = y[0].*part, b = y[lane(1)].*part, c = y[lane(2)].*part, d = y[3].*part;
        V u = _mm256_unpacklo_pd(a,b), v = _mm256_unpackhi_pd(a,b);
        V w = _mm256_unpacklo_pd(c,d), z = _mm256_unpackhi_pd(c,d);
        sink(0).*part       = _mm256_permute2f128_pd(u,w,0x20);
        sink(lane(1)).*part = _mm256_permute2f128_pd(v,z,0x20);
        sink(lane(2)).*part = _mm256_permute2f128_pd(u,w,0x31);
        sink(3).*part       = _mm256_permute2f128_pd(v,z,0x31);
    }

    static Z root(int p, int k, int period) {
        Z z;
        for (int j=0; j<4; ++j) {
            // Exact binary fraction of a turn. Reduce to [-pi/4,pi/4]
            // before conversion to radians, preserving axis zeros.
            double a = 4.0*p*(k+lane(j))/period;
            double m = std::nearbyint(a);
            double theta = (a-m)*(std::numbers::pi*0.5);
            double c = std::cos(theta), s = std::sin(theta);
            switch (int(m)&3) {
                case 0: z.r[j]= c; z.i[j]= s; break;
                case 1: z.r[j]=-s; z.i[j]= c; break;
                case 2: z.r[j]=-c; z.i[j]=-s; break;
                case 3: z.r[j]= s; z.i[j]=-c; break;
            }
        }
        return z;
    }
    static Coeff8 factors(int k, int period) {
        return factors8([&](int p){ return root(p,k,period); });
    }
};

template<bool Packed> struct AvxPlan final : Kernel {
    using IO = Layout<Packed>;
    using Tile = Z[4][4][8];
    alignas(64) Coeff8 middle[4], last[32];
    AvxPlan() {
        for (int s=0; s<4; ++s) middle[s] = IO::factors(4*s,128);
        for (int k=0; k<32; ++k) last[k] = IO::factors(4*k,1024);
    }

    void run(const double* src, double* dst) override {
        alignas(64) Z buf[32][8];
        for (int p=0; p<8; p+=4) {
            alignas(64) Tile tmp;
            for (int q=0; q<8; ++q) {
                auto y = plain16([&](int j){ return IO::load(src,p+8*q+64*j); });
                #pragma unroll
                for (int s=0; s<4; ++s) {
                    auto sink = [&](int a) -> Z& { return tmp[a][s][q]; };
                    IO::template transpose<&Z::r>(sink,&y[4*s]);
                    IO::template transpose<&Z::i>(sink,&y[4*s]);
                }
            }
            for (int a=0; a<4; ++a) for (int s=0; s<4; ++s) {
                auto y = scaled8([&](int q){ return tmp[a][s][q]; },middle[s]);
                #pragma unroll
                for (int t=0; t<8; ++t) buf[s+4*t][p+a] = y[t];
            }
        }
        for (int k=0; k<32; ++k) {
            auto y = scaled8([&](int p){ return buf[k][p]; },last[k]);
            #pragma unroll
            for (int u=0; u<8; ++u) IO::store(dst,4*k+128*u,y[u]);
        }
    }
    std::string label() const override { return "AVX1024"; }
};

template<int B, class Read>
__attribute__((always_inline)) inline A<B> plain(const Read& read) {
    if constexpr (B == 16) return plain16(read);
    else if constexpr (B == 4) return four<1>(read,0);
    else {
        static_assert(B == 8);
        auto a = four<2>(read,0), b = four<2>(read,1);
        A<8> y;
        auto join = [&]<int J>() {
            auto w = phase16<2*J>(b[J]);
            y[J] = add(a[J],w);
            y[J+4] = sub(a[J],w);
        };
        [&]<size_t... J>(std::index_sequence<J...>) {
            (join.template operator()<J>(), ...);
        }(std::make_index_sequence<4>{});
        return y;
    }
}

inline Z rotate(Z z, Z w) {
    return {vfmsq_f64(z.r*w.r,z.i,w.i), vfmaq_f64(z.i*w.r,z.r,w.i)};
}
inline Z shear(Z z, V t) {
    return {vfmsq_f64(z.r,z.i,t), vfmaq_f64(z.i,z.r,t)};
}
inline Z plus(Z z, Z x, V f) { return {vfmaq_f64(z.r,x.r,f),vfmaq_f64(z.i,x.i,f)}; }
inline Z minus(Z z, Z x, V f) { return {vfmsq_f64(z.r,x.r,f),vfmsq_f64(z.i,x.i,f)}; }

// R2/R4/R8 use ordinary complex rotations before a plain butterfly.
template<int R> struct Rotated {
    Z factor[R-1];
    template<class IO> void setup(int k, int n) {
        for (int i=1; i<R; ++i) factor[i-1] = IO::root(i,k,n);
    }
    template<class Read> inline A<R> apply(const Read& read) const {
        auto twiddle = [&](int j) { return j ? rotate(read(j),factor[j-1]) : read(0); };
        if constexpr (R==2) {
            auto a = twiddle(0), b = twiddle(1);
            return {add(a,b),sub(a,b)};
        } else return plain<R>(twiddle);
    }
};

// S4 folds cos(3 theta)/cos(theta) into the odd pair. For cos(theta)
// close to zero this ratio approaches -3. Digit 2 uses a full rotation.
struct Scaled4 {
    Z w;
    V t1,t3,ratio,d;
    template<class IO> void setup(int k, int n) {
        auto a = IO::root(1,k,n), b = IO::root(3,k,n);
        w = IO::root(2,k,n);
        t1 = a.i/a.r;
        t3 = b.i/b.r;
        ratio = b.r/a.r;
        d = a.r;
    }
    template<class Read> inline A<4> apply(const Read& read) const {
        auto a = read(0), b = shear(read(1),t1), c = rotate(read(2),w), e = shear(read(3),t3);
        auto p = add(a,c), q = sub(a,c), u = plus(b,e,ratio), v = minus(b,e,ratio);
        Z iv{-v.i,v.r};
        return {plus(p,u,d),plus(q,iv,d),minus(p,u,d),minus(q,iv,d)};
    }
};
struct Scaled8 {
    Coeff8 c;
    template<class IO> void setup(int k, int n) { c = IO::factors(k,n); }
    template<class Read> inline A<8> apply(const Read& read) const { return scaled8(read,c); }
};

#include "avx_tuned.hpp"

// A positive digit selects scaled twiddles, a negative one ordinary rotations.
// The initial transform has no twiddles. An empty schedule at N=1024 selects
// the previously tiled 16/S8/S8 control.
using Schedule = std::vector<int>;
std::vector<Schedule> schedules(size_t n) {
    std::vector<Schedule> out;
    if (n<64 || n>65536 || !std::has_single_bit(n)) return out;
    if (n==1024) out.emplace_back();
    int bits = std::countr_zero(n);
    for (int first : {2,3,4}) {
        int rest = bits-first;
        int fours = (3-rest%3)%3; // 2*fours == rest (mod 3)
        int eights = (rest-2*fours)/3;
        for (int sign : {1,-1}) {
            Schedule a{1<<first};
            if (first==2) a.insert(a.end(),fours,sign*4);
            a.insert(a.end(),eights,sign*8);
            if (first!=2) a.insert(a.end(),fours,sign*4);
            out.push_back(std::move(a));
        }
    }
    if (bits%3==1) {
        for (int sign : {1,-1}) {
            Schedule a{8};
            a.insert(a.end(),bits/3-1,sign*8);
            a.push_back(-2);
            out.push_back(std::move(a));
        }
    }
    if (bits>=8 && bits%2==0) {
        for (int sign : {1,-1}) {
            Schedule a{4};
            a.insert(a.end(),bits/2-1,sign*4);
            out.push_back(std::move(a));
        }
    }
    return out;
}

// One mixed-radix digit reversal is fused with the first 4x4 transpose.
// Intermediate stages are in place. The last writes directly to the user.
template<bool Packed> struct Mixed final : Kernel {
    using IO = Layout<Packed>;
    struct Stage {
        virtual ~Stage() = default;
        virtual void run(Z* buf, int n, double* dst) const = 0;
    };
    template<int R, class Twiddle> struct Merge final : Stage {
        int step;
        std::vector<Twiddle> table;
        explicit Merge(int span) : step(span/4), table(step) {
            for (int k=0; k<step; ++k) table[k].template setup<IO>(4*k,span*R);
        }
        template<bool Final> inline void merge(Z* buf, int n, double* dst) const {
            for (int g=0; g<n/4; g+=R*step) {
                for (int k=0; k<step; ++k) {
                    Z* base = buf+g+k;
                    auto y = table[k].apply([&](int i){ return base[step*i]; });
                    #pragma unroll
                    for (int i=0; i<R; ++i) {
                        if constexpr (Final) IO::store(dst,4*(k+i*step),y[i],n);
                        else base[step*i] = y[i];
                    }
                }
                if constexpr (Final) break; // exactly one group
            }
        }
        void run(Z* buf, int n, double* dst) const override {
            if (dst) merge<true>(buf,n,dst);
            else merge<false>(buf,n,nullptr);
        }
    };

    int n, first;
    std::string name;
    std::vector<int> offset;
    std::vector<Z> buf;
    std::vector<std::unique_ptr<Stage>> stages;

    Mixed(int n, const Schedule& a)
        : n(n), first(a.front()), name("AVX4/"+std::to_string(first)),
          offset(n/first), buf(n/4) {
        for (int r=0; r<n/first; ++r) {
            int j=r, pos=0;
            for (size_t t=a.size()-1; t>0; --t) {
                int radix=std::abs(a[t]);
                pos=pos*radix+j%radix;
                j/=radix;
            }
            offset[r] = pos*(first/4);
        }
        int span=first;
        for (size_t i=1; i<a.size(); ++i) {
            int radix=std::abs(a[i]);
            name += (a[i]>0 ? "/S" : "/R") + std::to_string(radix);
            switch (a[i]) {
                case 4: stages.push_back(std::make_unique<Merge<4,Scaled4>>(span)); break;
                case 8: stages.push_back(std::make_unique<Merge<8,Scaled8>>(span)); break;
                case -2: stages.push_back(std::make_unique<Merge<2,Rotated<2>>>(span)); break;
                case -4: stages.push_back(std::make_unique<Merge<4,Rotated<4>>>(span)); break;
                case -8: stages.push_back(std::make_unique<Merge<8,Rotated<8>>>(span)); break;
                default: throw std::logic_error("Invalid AVX radix");
            }
            span*=radix;
        }
        if (span!=n) throw std::logic_error("Invalid AVX factorization");
    }

    template<int B> void begin(const double* src) {
        int rows=n/B;
        for (int r=0; r<rows; r+=4) {
            auto y = plain<B>([&](int j){ return IO::load(src,r+j*rows,n); });
            #pragma unroll
            for (int s=0; s<B/4; ++s) {
                auto sink = [&](int a) -> Z& { return buf[offset[r+a]+s]; };
                IO::template transpose<&Z::r>(sink,&y[4*s]);
                IO::template transpose<&Z::i>(sink,&y[4*s]);
            }
        }
    }
    void run(const double* src, double* dst) override {
        switch (first) {
            case 4: begin<4>(src); break;
            case 8: begin<8>(src); break;
            case 16: begin<16>(src); break;
        }
        for (size_t i=0; i<stages.size(); ++i)
            stages[i]->run(buf.data(),n,i+1==stages.size() ? dst : nullptr);
    }
    std::string label() const override { return name; }
};

}

std::unique_ptr<Kernel> avx1024(bool packed) {
    if (packed) return std::make_unique<AvxPlan<true>>();
    return std::make_unique<AvxPlan<false>>();
}


unsigned avx_modes(size_t n) { return static_cast<unsigned>(schedules(n).size()); }

std::unique_ptr<Kernel> avx_plan(size_t n, bool packed, unsigned mode) {
    auto list = schedules(n);
    if (mode>=list.size()) throw std::out_of_range("Unsupported AVX length or mode");
    if (list[mode].empty()) return avx1024(packed);
    if (packed) return std::make_unique<Mixed<true>>(int(n),list[mode]);
    return std::make_unique<Mixed<false>>(int(n),list[mode]);
}

std::unique_ptr<Kernel> tuned_x86(size_t n,bool packed) {
    if(n==1024){
        if(packed)return std::make_unique<Flat<true>>();
        return std::make_unique<Flat<false>>();
    }
    if(n==65536){
        if(packed)return std::make_unique<Big<true>>();
        return std::make_unique<Big<false>>();
    }
    throw std::invalid_argument("tuned_x86 supports 1024 and 65536");
}
}
