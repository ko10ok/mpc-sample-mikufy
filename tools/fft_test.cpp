#include <cmath>
#include <cstdio>
#include <array>
constexpr int n=16;constexpr double M_PI=3.141592653589793;
int main() {
    std::array<float,n> real{},imag{},r2{},i2{};
    for(int j=0;j<n;++j){real[j]=std::sin(2*M_PI*3*j/n);imag[j]=0;}
    for(int len=2;len<=n;len*=2){int half=len/2,step=n/len;
        for(int start=0;start<n;start+=len)for(int k=0;k<half;++k){int a=start+k,b=a+half;const float c=std::cos(2*M_PI*k*step/n),s=std::sin(2*M_PI*k*step/n),r=real[b],i=imag[b],rr=r*c-i*s,ii=r*s+i*c;
            const float sumR=real[a]+rr;r2[a]=sumR;i2[a]=imag[a]+ii;const float diffR=real[a]-rr;r2[b]=diffR;i2[b]=imag[a]-ii;}
        real=r2;imag=i2;
    }
    for(int k=0;k<n;k++) std::printf("%d %g %g\n",k,std::hypot(real[k],imag[k]),std::atan2(imag[k],real[k]));
}
