// Diagnostic only. Uses Pimcu's real render() code, exposes private read-only members for measurement.
#define private public
#include "../src/MikuFy.cpp"
#undef private
#include <cstdio>
int main(){
    MikuFy fx;fx.prepare(44100,128);fx.set(kMix,100);fx.set(kVoice,0);
    Voice v;v.id=1;v.note=v.start=v.target=57.f;v.held=true;v.envelope=.4f;v.gate=1.f;v.age=1.f;v.glideTime=1.f;v.vowelListPosition=2.f;
    float l=0,r=0,amp=0;
    for(int n=0;n<16384;++n){
        if(n==12000){const float q=fx.vowel_.cutoff()/std::max(1.f,Miku::HzOfNote(v.note));std::printf("before render: phase=%g wavePhases=%g,%g,%g,%g,%g,%g, note=%g cutoff/hz=%g gain=%g held=%d\n",v.phase,v.wavePhase[0],v.wavePhase[1],v.wavePhase[2],v.wavePhase[3],v.wavePhase[4],v.wavePhase[5],v.note,q,fx.envelopeGain(3),int(v.held));}
        l=r=0;fx.render(v,l,r,amp,16,Glide::SCurve);
        if(n==12000){std::printf("after render: phase=%g l=%g env=%g gain=%g voicewave3=%g,wave4=%g\n",v.phase,l,v.envelope,fx.envelopeGain(3),v.wavePhase[2],v.wavePhase[3]);}
    }
    for(int h=1;h<=4;++h)std::printf("harmonic %d table gain %g level %g\n",h,fx.vowel_.gain(h),fx.vowel_.gain(h)*fx.envelopeGain(3));
}
