#include <cmath>
#include <cstdio>
#include <array>
#include <chrono>
constexpr int n=2048;constexpr double tau=6.283185307179586;
int main(){
    std::array<float,n> in{},r{},i{},rn{},nmi{},r2{},i2{};
    for(int j=0;j<n;++j){in[j]=std::sin(tau*11.73*float(j)/48000.f)*(.5f-.5f*std::cos(tau*float(j)/n));}
    // Tiny exact-input DFT check with forward -i convention, standard iterative FFT Cooley-Tukey.
    r=in;i.fill(0);
    // First bit-reverse the real input explicitly. All transforms then use identical decimation.
    for(int j=0;j<n;++j){int rev=0;for(int k=0;k<11;++k)rev=rev*2+((j>>k)&1);r2[rev]=r[j];i2[rev]=0;}
    r=r2;i=i2;
    for(int len=2;len<=n;len*=2){int half=len/2,step=n/len;
        for(int start=0;start<n;start+=len)for(int j=0;j<half;++j){int a=start+j,b=a+half;float c=cos(tau*j*step/n),s=-sin(tau*j*step/n),x=r[b],y=i[b],rr=x*c-y*s,ii=x*s+y*c;rn[a]=r[a]+rr;nmi[a]=i[a]+ii;rn[b]=r[a]-rr;nmi[b]=i[a]-ii;}
        r=rn;i=nmi;
    }
    for(int k:{0,1,10,11,12,13,14,20,100,500,1000})std::printf("k%d %g, %g ",k,r[k],i[k]);std::puts("");
    auto begin=std::chrono::steady_clock::now();float x=0;
    for(int z=0;z<100;++z){for(int k=0;k<=n/2;++k){float a=0,b=0;for(int j=0;j<n;++j){a+=in[j]*cos(tau*(k*j%n)/n);b+=in[j]*sin(tau*(k*j%n)/n);}x+=a*a+b*b;}}
    std::printf("direct sample %g time %g ms\n",x,std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count());
}
