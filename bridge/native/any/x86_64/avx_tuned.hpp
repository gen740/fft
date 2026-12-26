// Fixed Intel Core i9-9880H kernels. Included by avx1024.cpp.
// Include after Scaled8 inside the anonymous namespace of avx1024.cpp.
// A 32 x 32 DIT with two local codelets per dimension. Positive digits
// select S4/S8, negative digits select full complex rotations R4/R8.
template<int D>
using FlatStep = std::conditional_t<D==4, Scaled4,
                 std::conditional_t<D==8, Scaled8, Rotated<-D>>>;

template<bool Packed> struct Flat final : Kernel {
    static constexpr int D=Packed?4:-8, E=4, F=-8;
    using IO = Layout<Packed>;
    static constexpr int Q = D<0 ? -D : D, B = 32/Q;
    static constexpr int R = E<0 ? -E : E, P = F<0 ? -F : F;
    static_assert((B==4 || B==8) && R*P==32);
    alignas(64) FlatStep<D> head[B/4];
    alignas(64) FlatStep<E> center[8];
    alignas(64) FlatStep<F> tail[8][R];

    Flat() {
        for (int s=0; s<B/4; ++s) head[s].template setup<IO>(4*s,32);
        for (int k=0; k<8; ++k) {
            center[k].template setup<IO>(4*k,32*R);
            for (int t=0; t<R; ++t)
                tail[k][t].template setup<IO>(4*k+32*t,1024);
        }
    }

    // Each group computes four independent 32-point transforms. Incoming
    // lanes hold adjacent p. After the transpose lanes hold adjacent s.
    using Block = Z[8][32];
    static __attribute__((always_inline)) inline void first(
            const double* src, Block& buf, const FlatStep<D>* table) {
        for (int p=0; p<32; p+=4) {
            alignas(64) Z tmp[4][B/4][Q];
            #pragma clang loop unroll_count(Packed?2:1)
            for (int q=0; q<Q; ++q) {
                auto y=plain<B>([&](int j){ return IO::load(src,p+32*q+(1024/B)*j); });
                #pragma unroll
                for (int s=0; s<B/4; ++s) {
                    auto sink=[&](int a)->Z& { return tmp[a][s][q]; };
                    IO::template transpose<&Z::r>(sink,&y[4*s]);
                    IO::template transpose<&Z::i>(sink,&y[4*s]);
                }
            }
            #pragma clang loop unroll_count(Packed?2:1)
            for (int a=0; a<4; ++a) {
                #pragma clang loop unroll_count(Packed?2:1)
                for (int s=0; s<B/4; ++s) {
                    auto y=table[s].apply([&](int q){ return tmp[a][s][q]; });
                    #pragma unroll
                    for (int j=0; j<Q; ++j) buf[s+j*(B/4)][p+a]=y[j];
                }
            }
        }
    }

    // p = l + P*j. Fold the inter-dimension phase directly into the
    // final two codelets. Only one 2 KiB row is live during their join.
    void run(const double* src, double* dst) override {
        alignas(64) Block buf;
        first(src,buf,head);
        for (int k=0; k<8; ++k) {
            alignas(64) Z row[R][P];
            #pragma clang loop unroll_count(Packed?2:1)
            for (int l=0; l<P; ++l) {
                auto y=center[k].apply([&](int j){ return buf[k][l+P*j]; });
                #pragma unroll
                for (int t=0; t<R; ++t) row[t][l]=y[t];
            }
            #pragma clang loop unroll_count(Packed?2:1)
            for (int t=0; t<R; ++t) {
                auto y=tail[k][t].apply([&](int l){ return row[t][l]; });
                #pragma unroll
                for (int u=0; u<P; ++u) IO::store(dst,4*k+32*t+32*R*u,y[u]);
            }
        }
    }
    std::string label() const override {
        auto tag=[](int d){ return (d>0 ? "/S" : "/R")+std::to_string(d>0 ? d : -d); };
        return "Flat/"+std::to_string(B)+tag(D)+tag(E)+tag(F);
    }
};

// Include inside the anonymous namespace after Scaled8. Two three-stage
// passes with a single row-padded workspace. Four consecutive inputs become
// four adjacent frequencies in the first pass. No global permutation pass.
template<int Digit>
using BigStep = std::conditional_t<Digit==4,Scaled4,
                std::conditional_t<Digit==8,Scaled8,Rotated<-Digit>>>;

template<bool Packed> struct Big final : Kernel {
    static constexpr int R=16, Q_=8, B_=4, C_=8, D_=4, E_=4, T=Packed?2:4;
    using IO=Layout<Packed>;
    static constexpr int Q=Q_>0?Q_:-Q_, B=B_>0?B_:-B_, C=C_>0?C_:-C_;
    static constexpr int D=D_>0?D_:-D_, E=E_>0?E_:-E_;
    static constexpr int N=65536, M=R*Q*B, A=C*D*E, H=R/4, F=M/4;
    static constexpr int Rows=D*E, Groups=F/T;
    static_assert(A*M==N && H*Q%T==0 && Rows%4==0);
    // A group spans T vectors per row. Pad the large planes to avoid
    // touching the same L1 set on every load of a C-point butterfly.
    struct alignas(64) Plane {
        Z buf[Groups][Rows][T];
        Z gap[3];
    };
    alignas(64) BigStep<Q_> qtab[H];
    alignas(64) BigStep<B_> btab[H*Q];
    alignas(64) BigStep<C_> ctab[F];
    alignas(64) BigStep<D_> dtab[Groups][C][T];
    alignas(64) BigStep<E_> etab[Groups][C][D][T];
    Plane work[C];

    Big() {
        for(int k=0;k<H;++k)qtab[k].template setup<IO>(4*k,R*Q);
        for(int k=0;k<H*Q;++k)btab[k].template setup<IO>(4*k,M);
        for(int k=0;k<F;++k){
            ctab[k].template setup<IO>(4*k,M*C);
            for(int j=0;j<C;++j){
                dtab[k/T][j][k%T].template setup<IO>(4*k+M*j,M*C*D);
                for(int t=0;t<D;++t)
                    etab[k/T][j][t][k%T].template setup<IO>(4*k+M*(j+C*t),N);
            }
        }
    }

    // Input e+E*(d+D*(c+C*(b+B*(q+Q*r)))). Each column a holds four
    // independent length-M transforms. h can be placed directly into
    // its final frequency group because T divides H*Q.
    __attribute__((noinline)) void inner(const double* __restrict src) {
        for(int a=0;a<A;a+=4){
            alignas(64) Z panel[4][B][H*Q+1];
            for(int b=0;b<B;++b){
                alignas(64) Z tile[4][H][Q];
                #pragma clang loop unroll(disable)
                for(int q=0;q<Q;++q){
                    auto x=plain<R>([&](int r){
                        return IO::load(src,a+A*(b+B*(q+Q*r)),N);
                    });
                    #pragma unroll
                    for(int s=0;s<H;++s){
                        auto sink=[&](int l)->Z&{return tile[l][s][q];};
                        IO::template transpose<&Z::r>(sink,&x[4*s]);
                        IO::template transpose<&Z::i>(sink,&x[4*s]);
                    }
                }
                #pragma clang loop unroll(disable)
                for(int item=0;item<4*H;++item){
                    int l=item/H,s=item%H;
                    auto x=qtab[s].apply([&](int q){return tile[l][s][q];});
                    #pragma unroll
                    for(int u=0;u<Q;++u)panel[l][b][s+H*u]=x[u];
                }
            }
            auto& dst=work[a/Rows].buf;
            #pragma clang loop unroll(disable)
            for(int l=0;l<4;++l){
                #pragma clang loop unroll(disable)
                for(int k=0;k<H*Q;++k){
                    auto x=btab[k].apply([&](int b){return panel[l][b][k];});
                    #pragma unroll
                    for(int h=0;h<B;++h)
                        dst[k/T+h*(H*Q/T)][a%Rows+l][k%T]=x[h];
                }
            }
        }
    }

    // Finish T groups of four low frequencies together. The last two
    // tables are already in traversal order. No large-stride scratch
    // accesses between the final three butterflies.
    __attribute__((noinline)) void outer(double* __restrict dst) const {
        for(int g=0;g<Groups;++g){
            alignas(64) Z slab[C][Rows*T+1];
            #pragma clang loop unroll(disable)
            for(int k=0;k<Rows*T;++k){
                auto x=ctab[g*T+k%T].apply([&](int c){
                    return work[c].buf[g][k/T][k%T];
                });
                #pragma unroll
                for(int j=0;j<C;++j)slab[j][k]=x[j];
            }
            #pragma clang loop unroll(disable)
            for(int j=0;j<C;++j){
                alignas(64) Z tile[D][E*T];
                #pragma clang loop unroll(disable)
                for(int k=0;k<E*T;++k){
                    auto x=dtab[g][j][k%T].apply([&](int d){
                        return slab[j][k+E*T*d];
                    });
                    #pragma unroll
                    for(int t=0;t<D;++t)tile[t][k]=x[t];
                }
                #pragma clang loop unroll(disable)
                for(int k=0;k<D*T;++k){
                    int t=k/T,s=k%T;
                    auto x=etab[g][j][t][s].apply([&](int e){
                        return tile[t][s+T*e];
                    });
                    #pragma unroll
                    for(int v=0;v<E;++v)
                        IO::store(dst,4*(g*T+s)+M*(j+C*(t+D*v)),x[v],N);
                }
            }
        }
    }
    void run(const double* src,double* dst) override {
        inner(src);
        outer(dst);
    }
    std::string label() const override {
        auto tag=[](int r){ return (r>0?"/S":"/R")+std::to_string(r>0?r:-r); };
        return "Big"+std::to_string(T)+"/"+std::to_string(R)+tag(Q_)+tag(B_)+tag(C_)+tag(D_)+tag(E_);
    }
};

