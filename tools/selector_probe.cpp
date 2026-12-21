#include "Selector.h"
#include <cstdio>
#include <cmath>
int main(){
    for(float f:{220.f,261.6256f,440.f,880.f,1760.f}){
        mfy::HarmonicSelector<2048> t;t.prepare(44100);for(int n=0;n<26460;++n)t.push(.15f*std::sin((6.2831853f*f*n/44100)));
        std::printf("f %g frame %u peaks%d: ",f,t.frame,t.peakCount);for(auto& q:t.active)if(q.id)std::printf("%.3f c%.3f a%d m%d ",q.hz,q.confidence,q.age,q.miss);std::puts("");
    }
    mfy::HarmonicSelector<2048> t;t.prepare(44100);for(int n=0;n<88200;++n){float x=n/44100.f;float s=.20f*std::sin(6.2831853f*220*x)+.1f*std::sin(6.2831853f*440*x)+.05f*std::sin(6.2831853f*660*x);if(n>=44100)s+=.15f*std::sin(6.2831853f*329.6276*x);if(n>75200)t.push(s);}std::puts("mixed");for(auto&q:t.active)if(q.id)std::printf("%.3f c%.3f a%d m%d ",q.hz,q.confidence,q.age,q.miss);std::puts("");
    for(int k=0;k<150;++k){for(int i=0;i<256;++i)t.push(0.f);if(k%25==0){std::printf("rest%d active%d ",k,t.count);for(auto&q:t.active)if(q.id)std::printf("%.1f/%d/%u ",q.hz,q.miss,q.confidence>.5f);std::puts("");}}
}
