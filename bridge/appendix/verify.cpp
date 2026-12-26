#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <complex>
#include <vector>
#include <random>
#include <cassert>
#include <string>
#include <fstream>
using U=uint64_t;
U powmod(U a,U e,U p){U x=1;while(e){if(e&1)x=x*a%p;a=a*a%p;e>>=1;}return x;}
struct G{int a,b;double c;U z[2];};
int main(int argc,char**argv){
  bool quick=argc>2;
  FILE*f=fopen(argv[1],"r");assert(f);
  int n,L,ops;unsigned long long p0,p1,w0,w1;
  assert(fscanf(f,"%d%d%llu%llu%llu%llu%d",&n,&L,&p0,&p1,&w0,&w1,&ops)==7);
  U ps[2]={p0,p1},ws[2]={w0,w1};std::vector<int> out(2*n);
  for(int &k:out)assert(fscanf(f,"%d",&k)==1);
  std::vector<G> g(ops);
  for(auto& x:g){unsigned long long a,b;assert(fscanf(f,"%d%d%la%llu%llu",&x.a,&x.b,&x.c,&a,&b)==5);x.z[0]=a;x.z[1]=b;}
  fclose(f);
  std::vector<std::complex<long double>> roots(n);
  long double pi=acosl(-1.L);
  for(int k=0;k<n;k++){long double a=2*pi*k/n;roots[k]={cosl(a),sinl(a)};}
  std::vector<double> v(2*n+ops+1),inp(2*n);std::vector<U> u(v.size());double peak=0,rel=0;
  auto wire=[&](int i){return i<0?-v[-i]:v[i];};
  auto run=[&](){v[0]=0;std::copy(inp.begin(),inp.end(),v.begin()+1);for(int t=0;t<ops;t++)v[2*n+1+t]=std::fma(g[t].c,wire(g[t].b),wire(g[t].a));};
  std::mt19937_64 rng(740);std::uniform_real_distribution<double> uni(-1,1);
  for(int test=0;test<8;test++){
    for(auto &z:inp)z=uni(rng);
    if(test==0){std::fill(inp.begin(),inp.end(),0);inp[2]=1;}
    run();long double err=0,den=0;
    for(int k=0;k<n;k++){
      std::complex<long double> ref{};for(int j=0;j<n;j++)ref+=std::complex<long double>(inp[2*j],inp[2*j+1])*roots[(U(j)*k)%n];
      std::complex<long double> a(wire(out[2*k]),wire(out[2*k+1]));err+=norm(a-ref);den+=norm(ref);
    }
    rel=std::max(rel,std::sqrt(double(err/den)));
  }
  assert(rel<1e-10);
  if(quick){printf("nan,%.9g,0\n",rel);return 0;}
  for(int j=0;j<2*n;j++){
    std::fill(inp.begin(),inp.end(),0);inp[j]=1;run();
    for(int k=0;k<n;k++){
      auto ref=roots[(U(j/2)*k)%n];if(j%2)ref*=std::complex<long double>(0,1);
      peak=std::max(peak,double(std::abs(std::complex<long double>(wire(out[2*k]),wire(out[2*k+1]))-ref)));
    }
  }
  assert(peak<1e-9);
  // Independent defining Fourier matrix in two prime fields, every scalar basis.
  for(int field=0;field<2;field++){
    U p=ps[field],w=ws[field],i=powmod(w,L/4,p),inv2=(p+1)/2,invi=powmod(i,p-2,p),wn=powmod(w,L/n,p);
    std::vector<U> co(n),si(n);U t=1,ti=1,wi=powmod(wn,p-2,p);
    for(int k=0;k<n;k++){co[k]=(t+ti)*inv2%p;si[k]=(t+p-ti)*inv2%p*invi%p;t=t*wn%p;ti=ti*wi%p;}
    auto z=[&](int a){U x=u[a<0?-a:a];return a<0&&x?p-x:x;};
    for(int j=0;j<2*n;j++){
      std::fill(u.begin(),u.begin()+2*n+1,0);u[j+1]=1;
      for(int k=0;k<ops;k++)u[2*n+1+k]=(z(g[k].a)+z(g[k].b)*g[k].z[field])%p;
      for(int k=0;k<n;k++){
        int m=(U(j/2)*k)%n;U r=co[m],im=si[m];if(j%2){r=im?p-im:0;im=co[m];}
        if(z(out[2*k])!=r||z(out[2*k+1])!=im){fprintf(stderr,"MISMATCH n=%d field=%d j=%d k=%d\n",n,field,j,k);return 3;}
      }
    }
  }
  printf("%.9g,%.9g,%llu\n",peak,rel,(unsigned long long)8*n*n);
}
