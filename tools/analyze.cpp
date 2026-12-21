#include "mpc_plugin.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

static std::vector<float> readWav(const std::string& path) {
    std::vector<uint8_t> bytes; mpc::readFile(path,bytes);
    std::vector<float> result;
    if(bytes.size()<44) return result;
    uint32_t fmt=0,ch=0,bits=0,rate=0,size=0; size_t start=0;
    for(size_t p=12;p+8<=bytes.size();) {
        uint32_t len=bytes[p+4]|uint32_t(bytes[p+5])<<8|uint32_t(bytes[p+6])<<16|uint32_t(bytes[p+7])<<24;
        if(p+8ull+len>bytes.size())break;
        if(!std::memcmp(bytes.data()+p,"fmt ",4)) { fmt=bytes[p+8]|(bytes[p+9]<<8);ch=bytes[p+10]|(bytes[p+11]<<8);rate=bytes[p+12]|(bytes[p+13]<<8)|(bytes[p+14]<<16)|(bytes[p+15]<<24);bits=bytes[p+22]|(bytes[p+23]<<8); }
        if(!std::memcmp(bytes.data()+p,"data",4)){ start=p+8;size=len;break; }
        p+=8+len+(len&1);
    }
    const size_t count=size/(bits/8*ch);
    result.reserve(count);
    for(size_t frame=0;frame<count;++frame) {
        float a=0;
        for(uint32_t c=0;c<ch;++c) {
            const uint8_t* v=bytes.data()+start+(frame*ch+c)*bits/8;
            if(bits==16) a+=(short(v[0]|v[1]<<8))/32768.f/ch;
            if(bits==32&&fmt==3) {float yy;std::memcpy(&yy,v,4);a+=yy/ch;}
        }
        result.push_back(a);
    }
    return result;
}

static void analyze(const std::vector<float>& input,const std::vector<float>& output,const char* label)
{
    // Independent DFT of sliding 8192 sample frames, NOT the plugin's STFT.
    float signal[8192], cosine[2050], sine[2050],powers[2050];
    constexpr float Pi=3.14159265358979323846f;
    for(int k=0;k<=2048;++k){const double th=2*Pi*k/8192.0;cosine[k]=std::cos(th);sine[k]=std::sin(th);}
    std::printf("%s\n",label);
    for(double sec : {1.1,1.5,1.9,2.3,2.7,3.2}) {
        const int first=int(sec*44100);if(first+8192>int(output.size()))continue;
        double norm=0,peak=0,rms=0;
        for(int n=0;n<8192;++n){signal[n]=(output[first+n]+.4*output[first+n+8192])*(.54-.46*std::cos(2*Pi*n/8192));norm+=signal[n]*signal[n];rms+=output[first+n]*output[first+n];}
        peak=std::sqrt(norm/4096);
        for(int k=0;k<=2048;++k){float re=0,im=0;for(int n=0;n<8192;++n){re+=signal[n]*cosine[k*n&8191];im-=signal[n]*sine[k*n&8191];}re/=4096;im/=4096;powers[k]=re*re+im*im;}
        int m=0; for(int i=4;i<2048;++i)if(powers[i]>powers[m])m=i;
        const float estimated=m*44100.f/8192; // frequency only; pitch tolerance is reported as observed.
        std::printf("  t=%.1f peak=%g RMS(dB)=%.2f strongestHz=%.2f\n",sec,peak,10*std::log10(rms/8192),
            m>0&&m<2048 ? (m+(5*(std::log(powers[m-1])-std::log(powers[m+1])))/(6*(2*std::log(powers[m])-std::log(powers[m-1])-std::log(powers[m+1]))))*44100.f/8192 : estimated);
    }
}
int main(int argc,char** argv)
{
    if(argc<4)return 2;
    const auto input=readWav(argv[1]);const auto output=readWav(argv[2]);
    if(input.size()<8192||output.size()<8192){std::printf("Cannot read audio\n");return 1;}
    analyze(input,output,argv[3]);
    return 0;
}
