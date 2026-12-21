#include "Harmonic.h"
#include <cstdio>
#include <cmath>
int main(){
    mify::HarmonicTracker<2048> t;t.prepare(44100);
    for(int i=0;i<88200;++i){const float x=float(i)/44100.f;t.push(.32f*std::sin(mify::kTau*220.f*x));if(i%4096==0){std::puts("");std::printf("t=%.3f ",x);for(const auto& n:t.tracks)if(n.id)std::printf("%.3f/c%.2f/h%d/m%d ",n.hz,n.confidence,n.hits,n.missed);}}
    std::puts("");
}
