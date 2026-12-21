#include "Onsets.h"
#include <cstdio>
#include <cmath>
int main(){
    for(float sr:{44100.f,48000.f}){
      for(float first:{220.f,261.6256f,440.f}){for(float second:{0.f,329.6276f}){
        mify::PitchEvents<2048>p;p.prepare(sr);for(int i=0;i<int(sr*.65f);++i){float t=i/sr;p.push(.18f*std::sin(mify::kPI2*first*t)+.055f*std::sin(mify::kPI2*2*first*t)+.022f*std::sin(mify::kPI2*3*first*t)+(second? .15f*std::sin(mify::kPI2*second*t):0.f));}
        std::printf("sr=%g first=%g second=%g enabled=%d: ",sr,first,second,p.enabled);for(auto& n:p.notes)if(n.id)std::printf("%.3f(c%.3f,a%d,g%d) ",n.hz,n.confidence,n.age,n.gap);std::puts("");}
      }
      mify::PitchEvents<2048>p;p.prepare(sr);for(int i=0;i<int(sr*.72f);++i)p.push(.20f*std::sin(mify::kPI2*220.f*i/sr));std::printf("amp=.20 held %.2fs enabled=%d; ",.72,p.enabled);std::puts("");
    }
}
