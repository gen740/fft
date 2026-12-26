#include "tile.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>
int main() {
    constexpr int n=1024;
    alignas(128) double x[n]{},y[n]{},r[n]{},i[n]{};
    tile::E1024 base;
    tile::Three1024<16,8,8,1,1,1> all;
    tile::Three1024<8,8,16,0,0,1> mixed;
    tile::Three1024<8,8,16,1,1,1> all2;
    tile::Three1024<8,4,32,1,1,1> all3;
    double err[5]{};
    for(int component=0;component<2;++component)for(int j=0;j<n;++j){
        (component?y:x)[j]=1.;
        for(int method=0;method<5;++method){
            std::fill_n(r,n,std::numeric_limits<double>::quiet_NaN());
            std::fill_n(i,n,std::numeric_limits<double>::quiet_NaN());
            switch(method){
                case 0: base.x8<0,0,1>(x,y,r,i);break;
                case 1: all.run(x,y,r,i);break;
                case 2: mixed.run(x,y,r,i);break;
                case 3: all2.run(x,y,r,i);break;
                case 4: all3.run(x,y,r,i);break;
            }
            for(int k=0;k<n;++k){
                double t=2.*((j*k)&(n-1))/n,c=__cospi(t),s=__sinpi(t);
                double re=component?-s:c,im=component?c:s;
                double e=std::hypot(r[k]-re,i[k]-im);
                assert(e<1e-13);
                err[method]=std::max(err[method],e);
            }
            for(int k=0;k<n;++k)assert(x[k]==(!component&&k==j)&&y[k]==(component&&k==j));
        }
        (component?y:x)[j]=0.;
    }
    const char* names[]={"ct8_001","ct16_8_8_111","ct8_8_16_001","ct8_8_16_111","ct8_4_32_111"};
    std::puts("method,scalar_basis_vectors,complex_coefficients,max_abs_error");
    for(int j=0;j<5;++j)std::printf("%s,2048,2097152,%.17g\n",names[j],err[j]);
}
