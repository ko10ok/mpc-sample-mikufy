#include "Harmonic.h"
#include <cstdio>
#include <cmath>
int main(){
    constexpr float sr=44100.f;
    mify::HarmonicTracker<2048> s;
    for(int i=0;i<22050;++i){float t=i/sr;s.push(.22f*std::sin(mify::kTau*261.6256f*t)+.1f*std::sin(mify::kTau*523.2512f*t)+.04f*std::sin(mify::kTau*784.877f*t));}
    std::printf("hop=%d serial=%u peaks=%d floor=%g\n",s.hop,s.serial,s.peakCount,s.floor);
    for(int i=0;i<8;++i)std::printf("peak %.4f ",s.peakNote[i]);std::puts("");
    for(int j=0;j<8;++j)std::printf("track id=%u age=%d gap=%d hz=%g note=%g conf=%g\n",s.tracks[j].id,s.tracks[j].age,s.tracks[j].gap,s.tracks[j].hz,s.tracks[j].note,s.tracks[j].confidence);
    for(int k:{130,261,522,783})std::printf("p%d=%g at=%g ",k,s.p[k],s.at(k+2.f));std::puts("");
}
