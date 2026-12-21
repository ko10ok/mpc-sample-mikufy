#define private public
#define protected public
#include "../src/MikuFy.cpp"
#undef private
#include <cstdio>
int main(){
    MikuFy fx;fx.prepare(44100,128);fx.set(kMix,100);fx.set(kVoice,0);
    const float* in[2];float* out[2];float l[128],r[128],ol[128],orr[128];in[0]=l;in[1]=r;out[0]=ol;out[1]=orr;
    mpc::ProcessContext ctx;ctx.sampleRate=44100;ctx.numFrames=128;ctx.numInputs=2;ctx.numOutputs=2;ctx.inputs=in;ctx.outputs=out;
    for(int b=0;b<1100;++b){
        for(int i=0;i<128;++i){l[i]=r[i]=.32f*std::sin(mpc::dsp::kTwoPi*220.f*float(b*128L+i)/44100.f);}fx.process(ctx);
        if(b%100==0){const auto& e=fx.mid_;int k=0;while(k<8&&!e.notes[k].id)++k;if(k==8)k=0;float wl=0.f,wr=0.f;fx.renderVoice(fx.upper_,wl,wr,6,Glide::SCurve);std::printf("b%d epoch=%u note=%g id=%u age=%d enabled=%d upper=%u e=%.4f ph=%.6f phaseInc=%.4f L=%.4f wet=%.6f wave0=%.4f ctrl=%.4f\n",b,e.epoch,e.notes[k].hz,e.notes[k].id,e.notes[k].age,e.enabled,fx.upper_.id,fx.upper_.envelope,fx.upper_.phase,fx.upper_.end,fx.upper_.glideSeconds,wl,fx.vowel_.render(0, fx.upper_.phase,1),fx.get(kClock));}
    }
}
