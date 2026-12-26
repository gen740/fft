// Evaluate the *entire* polynomial matrix on every root of z^(n/2)+1.
// The wrapper bounds the integer numerator of each possible residual.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <thread>
#include <vector>
using U=uint32_t;
using W=uint64_t;
struct Gate {int x,y; U c;};
struct Poly {U shift;std::vector<std::pair<U,int64_t>> terms;};
struct Program {
    U n;
    std::vector<Poly> constants;
    std::vector<Gate> gates;
    std::vector<U> out;
    Program(){
        U c,g;
        std::cin>>n>>c>>g;
        assert(n>=4&&n<=1024&&!(n&(n-1)));
        constants.resize(c);
        for(auto& p:constants){
            U count;
            std::cin>>p.shift>>count;
            p.terms.resize(count);
            for(auto& [i,a]:p.terms)std::cin>>i>>a;
        }
        gates.resize(g);
        for(auto& t:gates)std::cin>>t.x>>t.y>>t.c;
        out.resize(2*n);
        for(auto& j:out)std::cin>>j;
        assert(std::cin);
    }
};
template<U p> U power(U a,U e){
    W v=1;
    while(e){if(e&1)v=v*a%p;a=W(a)*a%p;e/=2;}
    return v;
}
template<U p> void test(const Program& s,unsigned start,unsigned stride) {
    const U n=s.n;
    assert((p-1)%n==0);
    const U base=power<p>(3,(p-1)/n);
    assert(power<p>(base,n/2)==p-1);
    std::vector<U> alpha(n),cs(n),coeff(s.constants.size());
    std::vector<U> x(1+2*n+s.gates.size());
    for(unsigned j=start;j<n/2;j+=stride){
        U root=power<p>(base,2*j+1);
        alpha[0]=1;
        for(U i=1;i<n;++i)alpha[i]=W(alpha[i-1])*root%p;
        assert(alpha[n/2]==p-1);
        for(U i=0;i<n;++i)cs[i]=W(alpha[i]+alpha[(-i)&(n-1)])*((p+1)/2)%p;
        for(U k=0;k<coeff.size();++k){
            auto& v=s.constants[k];
            W a=0;
            for(auto [i,c]:v.terms){
                assert(i<n/2);
                a=(a+W((c%int64_t(p)+p)%p)*alpha[i])%p;
            }
            coeff[k]=a*power<p>((p+1)/2,v.shift)%p;
        }
        assert(coeff[0]==1);
        struct Step {U a,b,c,neg;};
        std::vector<Step> steps;
        steps.reserve(s.gates.size());
        for(auto [a,b,c]:s.gates){
            U factor=coeff[c];
            if(b<0)factor=p-factor;
            steps.push_back({U(std::abs(a)),U(std::abs(b)),factor,U(a<0)});
        }
        for(U h=0;h<2*n;++h){
            x[h+1]=1;
            U k=2*n;
            for(const Step& z:steps){
                U a=x[z.a];
                U b=x[z.b];
                if(z.neg)a=p-a;
                x[++k]=(a+W(b)*z.c)%p;
            }
            for(U i=0;i<2*n;++i){
                U arg=(h/2)*(i/2);
                if((h^i)&1)arg+=(h&1)?n/4:3*n/4;
                assert(x[s.out[i]]==cs[arg&(n-1)]);
            }
            x[h+1]=0;
        }
    }
}
int main(){
    Program prog;
    std::thread thread1(test<998244353>,std::cref(prog),0,2);
    std::thread thread2(test<1004535809>,std::cref(prog),0,2);
    std::thread thread3(test<998244353>,std::cref(prog),1,2);
    test<1004535809>(prog,1,2);
    thread1.join();thread2.join();thread3.join();
    std::cout<<"verified\n";
}
