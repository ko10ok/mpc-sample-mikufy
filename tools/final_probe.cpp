#include "FinalPitch.h"
#include <cstdio>
#include <cmath>
int main(){
    auto run=[](auto& p,float sr,float sec,float f1,float f2=0,float f3=0){
        for(int i=0;i<int(sec*sr);++i){const float x=i/sr;float sig=.21f*std::sin(mf::kPi2*f1*x)+.085f*std::sin(mf::kPi2*2*f1*x)+.036f*std::sin(mf::kPi2*3*f1*x);if(f2>0)sig+=.16f*std::sin(mf::kPi2*f2*x);if(f3>0)sig+=.16f*std::sin(mf::kPi2*f3*x);p.input(sig);}
        std::printf("sr %.0f hops %u: ",sr,p.serial);for(auto& s:p.active)if(s.id)std::printf("%.2fHz(c%.2f,h%d,m%d) ",s.hz,s.confidence,s.hits,s.miss);std::puts("");
    };
    mf::PitchEstimate<1024> small;run(small,44100,.6f,261.6256f);
    mf::PitchEstimate<2048> mid;run(mid,44100,.6f,261.6256f);run(mid,44100,.6f,220.f);
    mf::PitchEstimate<4096> big;run(big,44100,1.1f,261.6256f);
    mf::PitchEstimate<2048> harmonics;run(harmonics,44100,.5f,261.6256f);run(harmonics,44100,.5f,261.6256f,523.2512f);run(harmonics,44100,.5f,261.6256f,523.2512f,329.6276f);
    for(float amp:{.032f,.12f,.4f}){mf::PitchEstimate<2048> a;for(int i=0;i<22050;++i)a.input(amp*std::sin(mf::kPi2*220.f*i/44100));std::printf("amp %.3f ",amp);for(auto& s:a.active)if(s.id)std::printf("%.3fHz %.2f  ",s.hz,s.confidence);std::puts("");}
    mf::PitchEstimate<2048> otherRate;run(otherRate,48000,.5f,261.6256f);
}
