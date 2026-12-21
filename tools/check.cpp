// Debug-mode helpers for the SDK simulator process, not part of the plugin. MIT.
#include <cstdio>
#include <cmath>
#define private public
#include "MikuFy.cpp"
#undef private
constexpr float gateTargetOf(const Voice& v)
{
    const float present = (v.pendingSerial == UINT32_MAX - 1u || v.ageSeconds > 0.0f) ? 1.0f : 0.045f;
    const float audible = v.age > 0.0f && v.newPhrase == 0 ? present * .76f * std::min(1.0f, v.weight / .035f) : 0.0f;
    return audible * .65f;
}
int main()
{
    MikuFy p;
    printf("automatic folder %s\n",mpc::pluginFolder().c_str());
    p.prepare(44100,128);
    printf("loaded=%d validated=%d tracks=%d percent\n",int(p.vowel_.available),int(p.vowel_.validate()),p.spectrum_.active());
    for(int j=0;j<6;++j){auto&ww=p.vowel_; float e=0,pk=0; for(int i=0;i<8192;++i){float x=ww.read(j,28,0,float(i)/8192);e+=x*x;pk=std::max(pk,std::abs(x));}printf("slot %d row28 rms=%g peak=%g\n",j,std::sqrt(e/8192),pk);}
    float inL[128]{},inR[128]{},outL[128]{},outR[128]{};
    const float* in[2]={inL,inR}; float* out[2]={outL,outR};
    mpc::ProcessContext ctx; ctx.inputs=in; ctx.outputs=out; ctx.numInputs=2; ctx.numOutputs=2;ctx.numFrames=128;ctx.sampleRate=44100;
    p.set(kMix,100);p.set(kVoice,0);p.set(kGlide,0);
    unsigned phase=0;
    for(int nn=0;nn<4300;++nn){
        for(int i=0;i<128;++i){
            const float v=.33f*std::sin(2*mpc::dsp::kPi*220*(phase+i)/44100);
            inL[i]=inR[i]=v;
        }
        p.process(ctx); phase+=128;
        if(nn%2==0 && (nn==270||nn==280||nn==288||nn==291||nn==294||nn==300||nn==310)){
            printf("frame %u seq=%u active=%d voice",phase,p.spectrum_.serial(),p.spectrum_.active());
            for(int i=0;i<10;++i){auto&v=p.voices_[i];if(v.live)printf(" [i%d age=%.0f note=%.0f->%.0f pr=%d attack=%.3f live=%d gate=%.2f]",i,v.age,v.start,v.target,int(v.priority),v.attack,int(v.live),v.gate);}
            const auto* tr=p.spectrum_.tracks();
            for(int i=0;i<p.spectrum_.active();i++)printf(" %.2f(%.2f)",tr[i].note,tr[i].confidence);
            printf(" state: wet=%.4f output=",p.wet_.value());
            for(int i=88;i<100;i++)printf("%.4f ",outL[i]);
            const auto& vv=p.voices_[0];
            printf(" env gate %.3f aud=%.2f pr=%d age=%.0f w=%.3f,new=%d atTarget=%d,pause=%d,prog=%.2f,pos=%.7f,conf=%.2f,active=%u,pending=%u;\n",vv.gate,vv.audible,vv.priority,vv.age,vv.weight,vv.newPhrase,vv.atTarget,int(vv.newPhrase > 0),vv.pitchProgress,vv.position,vv.previousWeight+(vv.weight-vv.previousWeight)*vv.grain,p.activeSerial_,vv.pendingSerial);
        }
    }
}
