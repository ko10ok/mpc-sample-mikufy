#define private public
#include "../src/MikuFy.cpp"
#undef private
#include <cstdio>
int main(){
    MikuFy fx;fx.prepare(44100,128);fx.set(kMix,100);fx.set(kVoice,0);
    std::array<float,128> l{},r{},ol{},orr{};const float* in[2]={l.data(),r.data()};float* out[2]={ol.data(),orr.data()};
    mpc::ProcessContext c;c.sampleRate=44100;c.numFrames=128;c.numInputs=2;c.numOutputs=2;c.inputs=in;c.outputs=out;
    for(int b=0;b<50;++b){
        for(int i=0;i<128;++i)l[i]=r[i]=0.f;fx.process(c);
    }
    auto& v=fx.upper_;std::printf("at zero: id=%u mode=%d vol=%g note=%g age=%g held=%d fader=%g mix=%g\n",v.id,fx.mode_,v.envelope,v.note,v.age,int(v.held),fx.wet_.value(),fx.mix_.value());
    float a=0;for(int b=0;b<1150;++b){
        for(int i=0;i<128;++i)l[i]=r[i]=.32f*std::sin(mpc::dsp::kTwoPi*220.f*float(b*128+i)/44100.f);fx.process(c);
        a+=ol[64]*ol[64];
        if(b==5||b==50||b==200||b==400||b==600||b==1000||b==1149){const auto&n=fx.mid_.notes[0];std::printf("b%d wet=%g ph=%g env=%g note=%g hold=%d mode=%d L=%g ep=%u n=%u id=%u hz=%g gap=%d auto=%d age=%d enab=%d\n",b,fx.wet_.value(),v.phase,v.envelope,v.note,int(v.held),fx.mode_,ol[64],fx.mid_.epoch,n.id,n.hz,n.gap,int(n.autoPlay),n.age,fx.mid_.enabled);}
    }
    std::puts("");
    // Separately, inspect D-I-A-G oscillator source values (no I/O involved).
    for(int i=0;i<8;++i){float x=fx.vowel_.render(0,float(i)*220.f/44100.f,1);std::printf("osc %.6f ",x);}std::printf("rms=%g\n",std::sqrt(a/1150));
}
