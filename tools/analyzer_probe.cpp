#include "PitchTracker.h"
#include <cstdio>
#include <cmath>
int main(){
    constexpr float sr=44100.f;
    miku_pitch::CentroidTracker<2048> t;t.prepare(sr);
    for(int i=0;i<88150;++i){float x=i/sr;t.push(.3f*std::sin(miku_pitch::kTau*220.f*x));if(i%2048==0)std::printf("t=%.3f notes=%d ",x,t.count);if(i%4096==0){for(auto n:t.notes)if(n.id)std::printf("%.2fHz/c%.2f/h%d/l%d ",n.hz,n.confidence,n.hits,n.life);std::puts("");}}
}
