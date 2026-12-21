#define private public
#include "FFTCensus.h"
#include <cstdio>
#include <cmath>
int main(){
    constexpr float sr=44100.f;
    miku::Spectrum s;s.prepare(sr);s.selectWindow(1);
    for(float amp:{.16f,.25f,.36f}){for(int i=0;i<int(.6f*sr);++i){float t=float(i)/sr;s.push(amp*std::sin(6.2831853f*220.f*t)+.35f*amp*std::sin(6.2831853f*440.f*t)+.17f*amp*std::sin(6.2831853f*660.f*t),0);}std::printf("amp %g threshold=%g: ",amp,s.threshold);for(int j=0;j<s.active();++j)std::printf("(rank %.1f %.3fnot %.2fHz) ",s.ranking[j],s.tracks()[j].note,s.tracks()[j].frequency);std::puts("");s.prepare(sr);}
    for(int mode=0;mode<3;++mode){
        miku::Spectrum s;s.prepare(sr);s.selectWindow(mode);
        std::printf("FFT mode=%d size=%d hop=%d\n",mode,s.size,s.hop);
        auto render=[&](float sec,float a=-1,float b=-1){for(int i=0;i<int(sec*sr);++i){float t=float(i)/sr;float x=.22f*std::sin(6.2831853f*220.f*t)+.085f*std::sin(6.2831853f*440.f*t)+.040f*std::sin(6.2831853f*660.f*t);s.push(x+(a>0?.17f*std::sin(6.2831853f*a*t):0.f)+(b>0?.16f*std::sin(6.2831853f*b*t):0.f),0);}};
        render(.6f);std::printf("A3 harmonics -> %d:",s.active());for(int j=0;j<s.active();j++)std::printf(" %.2f",s.tracks()[j].note);std::puts("");
        render(.4f,261.6256f);std::printf("A3+C4 -> %d:",s.active());for(int j=0;j<s.active();j++)std::printf(" %.2f",s.tracks()[j].note);std::puts("");
        render(.4f,329.6276f);std::printf("A3+C4+E4 -> %d:",s.active());for(int j=0;j<s.active();j++)std::printf(" %.2f",s.tracks()[j].note);std::puts("");
        render(.45f,0.f,0.f);std::printf("silent -> %d\n",s.active());
    }
}
