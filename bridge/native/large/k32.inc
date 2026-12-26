// Radix decomposition controls for the middle stage.
template<int Mode,int Kind,class Read>
__attribute__((always_inline)) inline tile::A<32> middle32(const Read& read){
    if constexpr(Mode==0)return fft<32,1>(read,0);
    else if constexpr(Mode<=2) {
        auto a=kernel<(Mode==2)?Kind:0,16>([&](int j){return read(j*2);});
        auto b=kernel<(Mode==2)?Kind:0,16>([&](int j){return read(j*2+1);});
        tile::A<32> out;
        [&]<size_t... K>(std::index_sequence<K...>){
            ((b[K]=rot<K>(b[K]),out[K]=plus(a[K],b[K]),out[K+16]=minus(a[K],b[K])),...);
        }(std::make_index_sequence<16>());
        return out;
    } else if constexpr(Mode<=4){
        std::array<tile::A<8>,4> u;
        #pragma clang loop unroll(full)
        for(int d=0;d<4;++d)
            u[d]=kernel<Mode==4?Kind:0,8>([&](int j){return read(4*j+d);});
        tile::A<32> out;
        auto mix=[&]<int K>(){
            auto y=f4(u[0][K],rot<K>(u[1][K]),rot<2*K>(u[2][K]),rot<3*K>(u[3][K]));
            #pragma clang loop unroll(full)
            for(int j=0;j<4;++j)out[8*j+K]=y[j];
        };
        [&]<size_t... K>(std::index_sequence<K...>){
            (mix.template operator()<K>(),...);
        }(std::make_index_sequence<8>());
        return out;
    } else {
        std::array<tile::A<4>,8> u;
        #pragma clang loop unroll(full)
        for(int d=0;d<8;++d)
            u[d]=kernel<0,4>([&](int j){return read(8*j+d);});
        tile::A<32> out;
        auto mix=[&]<int K>(){
            tile::A<8> z;
            [&]<size_t... D>(std::index_sequence<D...>){
                ((z[D]=rot<D*K>(u[D][K])),...);
            }(std::make_index_sequence<8>());
            auto y=kernel<Mode==6?Kind:0,8>([&](int d){return z[d];});
            #pragma clang loop unroll(full)
            for(int j=0;j<8;++j)out[4*j+K]=y[j];
        };
        [&]<size_t... K>(std::index_sequence<K...>){
            (mix.template operator()<K>(),...);
        }(std::make_index_sequence<4>());
        return out;
    }
}
