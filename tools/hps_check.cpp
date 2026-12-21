#define private public
#include "FinalPitch.h"
#undef private
#include <cstdio>
#include <cmath>
int main(){
    mf::PitchEstimate<2048> a;
    for(int i=0;i<22050;++i)a.input(.3f*std::sin(mf::kPi2*220.f*i/44100.f));
    std::printf("power220=%g p440=%g p660=%g largest=%g n=%d\n",a.value(220),a.value(440),a.value(660),a.peek(),a.peakCount);
    for(int j=0;j<10;++j)std::printf("%.3f %.6g ",a.peaks[j].hz,a.peaks[j].magnitude);std::puts("");
    for(auto r:a.active)if(r.id)std::printf("%.3f c %.3f h %d ",r.hz,r.confidence,r.hits);std::puts("");
#undef private
}
