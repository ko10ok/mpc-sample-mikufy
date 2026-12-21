#include "Final.h"
#include <cstdio>
#include <cmath>
int main(){
    for(float f:{55.f,110.f,220.f,261.6256f,440.f,659.2551f,880.f,1760.f}){
        mfy::CoherentMeter<2048> t;t.prepare(44100);for(int n=0;n<8000;++n)t.push(.15f*std::sin(mfy::kTurn*f*n/44100)+.04f*std::sin(2*mfy::kTurn*f*n/44100)+.015f*std::sin(3*mfy::kTurn*f*n/44100));
        std::printf("f %g %u %d: ",f,t.frame,t.count);for(auto& q:t.tracked)if(q.id)std::printf("%.3f/c%.3f/a%d/g%d ",q.hz,q.confidence,q.age,q.gap);std::puts("");
    }
    mfy::CoherentMeter<2048> t;t.prepare(44100);for(int n=0;n<66150;++n){float s=.20f*std::sin(mfy::kTurn*220.f*n/44100)+.12f*std::sin(mfy::kTurn*440.f*n/44100)+.06f*std::sin(mfy::kTurn*660.f*n/44100);if(n>44100)s+=.15f*std::sin(mfy::kTurn*329.6276f*n/44100);t.push(s);}std::puts("mixed ");for(auto&q:t.tracked)if(q.id)std::printf("%.3f/c%.3f/a%d/g%d ",q.hz,q.confidence,q.age,q.gap);
    for(int k=0;k<20;++k){for(int i=0;i<256;++i)t.push(0.f);if(k%5==0){std::printf("rest%d count%d ",k,t.count);for(auto& q:t.tracked)if(q.id)std::printf("%.1f/a%d/g%d ",q.hz,q.age,q.gap);std::puts("");}}
}
