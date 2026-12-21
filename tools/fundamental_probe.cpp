#include "Fundamental.h"
#include <cstdio>
#include <cmath>
int main(){
    constexpr float sr=44100.f;
    auto run=[&](size_t bytes,float hzA,float hzB=0){
       mify::FundamentalBank bank;bank.prepare(sr);bank.rebuild(int(bytes));
       int n=0;for(int i=0;i<int(sr*.7f);++i){float t=i/sr;bank.push(.22f*std::sin(6.2831853f*hzA*t)+.09f*std::sin(12.56637f*hzA*t)+.04f*std::sin(18.84955f*hzA*t)+(hzB>0?.16f*std::sin(6.2831853f*hzB*t):0.f),128);++n;}
       std::printf("%zu: power=%g peak=%g max=%g seeds=%d ",bytes,bank.power[0],bank.power[12],bank.power[50],bank.seedCount);for(int q:{0,1,2})std::printf(" p%d=%g",q,bank.power[q]);for(int j=0;j<bank.seedCount;++j)std::printf("%.5fHz/%.4fmidi/s%.3f ",bank.seeds[j].frequency,bank.seeds[j].note,bank.seeds[j].strength);std::puts("");
    };
    for(size_t bytes:{1024,2048,4096}){run(bytes,222.22f);run(bytes,330.0f);run(bytes,466.1638f,261.6256f);run(bytes,261.6256f,329.6276f);}
    mify::FundamentalBank bank;bank.prepare(sr);bank.rebuild(2048);int n=0;for(int i=0;i<int(sr*2);++i){float t=i/sr,s=0;for(int each:{57,60,64})s+=.17f*std::sin(6.2831853f*mify::FundamentalBank::hz(float(each))*t);float im=0;bank.push(s,128);if(++n==128){n=0;std::printf("triad track %u: ",bank.generation);for(auto& t:bank.tracks)std::printf("%.2f ",t.note);std::puts("");}}
}
