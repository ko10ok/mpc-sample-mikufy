#define private public
#define protected public
#include "../src/MikuFy.cpp"
#include <cstdio>
int main(){
    MikuFy fx;fx.prepare(44100,128);fx.set(kMix,100);fx.set(kVoice,0);
    std::array<float,128> l{},r{};mpc::ProcessContext c;c.sampleRate=44100;c.numFrames=128;c.numInputs=2;c.numOutputs=2;
    float inputs[2][128],outs[2][128];for(int i=0;i<128;++i){inputs[0][i]=inputs[1][i]=.32f*std::sin(fx.rate_*2.0f*kTwoPi*float(i+0)/fx.rate_);}
    const float* in[2]={inputs[0],inputs[1]};float* out[2]={outs[0],outs[1]};c.inputs=in;c.outputs=out;
    for(int block=0;block<1400;++block){
        for(int k=0;k<128;++k){const long i=block*128L+k;inputs[0][k]=.32f*std::sin(kTwoPi*220.f*float(i)/44100.f);inputs[1][k]=inputs[0][k];}
        fx.process(c);
        if(block>35&&block<41){const auto&t=fx.estimator_;std::printf("T %d epoch=%u ids",block,t.epoch);for(auto q:t.notes)std::printf(" %u:%d:%g",q.id,q.age,q.hz);std::puts("");}
        if(block%140==0){const auto& t=fx.estimator_;std::printf("B%d epoch=%u enabled=%d env=%.5f wet=%.4f pitch=%g conf=%g voice=%u L=%.5f age=%d gap=%d\n",block,t.epoch,t.enabled,fx.voices[0].envelope,fx.wet_.value(),t.notes[0].hz,t.notes[0].confidence,fx.voices[0].id,outs[0][50],t.notes[0].age,t.notes[0].gap);}
    }
    mify::Vowels va;va.rate_=44100;va.prepare(220,0,6);std::printf("vowel gains ");for(int h=1;h<=6;++h)std::printf("%g ",va.gain(h));std::puts("");
}
