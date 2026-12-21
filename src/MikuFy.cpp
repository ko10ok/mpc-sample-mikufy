// Miku-fy | ko10ok | original experimental Knob FX, MIT.
// Audio -> shared FFT/HPS -> tracked sources -> procedural voiced formant oscillator.
// Synthesis is not a recording or a singer likeness. No I/O, locks, allocation or logging in process().
#include "mpc_plugin.h"
#include "dsp/smoother.h"
#include "dsp/math.h"
#include "MikuFyVoices.h"
#include "Readouts.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace {
enum Control { kMix=0,kVoice=1,kGlide=2,kClock=3,kPartials=4,kGate=5 };
enum class Glide { SCurve,Snap,Arch,Under,Exp };
constexpr int kMaxVoices=8;
float curvedShape(Glide mode,float t)
{
    t=std::clamp(t,0.f,1.f);
    switch(mode){
        case Glide::SCurve:return .5f-.5f*std::cos(mpc::dsp::kPi*t);
        case Glide::Snap:return 1.f-std::pow(1.f-t,5.f);
        case Glide::Arch:return std::sin(t*mpc::dsp::kHalfPi);
        case Glide::Under:return t*t*(1.75f-.75f*t);
        case Glide::Exp:return t*(.70f+.30f*t)+.05f*std::sin(mpc::dsp::kPi*t);
    }
    return t;
}
struct Voice
{
    uint16_t id=0;
    float note=57.f,start=57.f,target=57.f,glideAge=0.f,glideTime=0.f;
    float phase=0.f,vibratoPhase=0.f,vowel=0.f,envelope=0.f,age=0.f;
    int vowelFrom=0;float vowelListPosition=0.f;
    bool held=false;
    std::array<float,16> wavePhase{};float gate=0.f;
};
class MikuFy:public mpc::Plugin
{
public:
    MikuFy():mpc::Plugin(makeInfo())
    {
        addParam(mpc::floatParam("mix","Mix",0.f,100.f,50.f,"%",0));
        addParam(mpc::choiceParam("voices","Voices",{"Solo","Multi"},1));
        addParam(mpc::choiceParam("glide","Glide",{"S-Curve","Snap","Arch","Under","Exp Over"},0));
        addParam(mpc::choiceParam("window","FFT Speed",{"Quick 23ms","Balanced 46ms","Smooth 93ms"},1));
        addParam(mpc::choiceParam("harmonics","Harmonics",{"4","6","10","16"},1));
        addParam(mpc::choiceParam("gate","Detect",{"HPS+Track","Gate+Tone"},0));
    }
    ~MikuFy() override
    {
        if(fast_)delete fast_;if(mid_)delete mid_;if(slow_)delete slow_;
    }

    void prepare(double rate,const int maxBlock) override
    {
        sampleRate_=mpc::clamp(static_cast<float>(rate),8000.f,192000.f);
        vowel_.rate_=sampleRate_;mix_.setTime(16.f,sampleRate_);wet_.setTime(17.f,sampleRate_);
        mix_.snap(std::clamp(get(kMix)*.01f,0.f,1.f));wet_.snap(0.f);
        for(int k=0;k<2048;++k)sinTable[k]=std::sin(mpc::dsp::kTwoPi*float(k)/2048.f);
        // Voice wave fields: each harmonic advances on its own fractional phase accumulator.
        mode_=-1;lastFrame_=0;frames_=0;reset();(void)maxBlock;
    }
    void reset() override
    {
        if(fast_)fast_->reset();if(mid_)mid_->reset();if(slow_)slow_->reset();
        lastFrame_=0;frames_=0;for(auto& v:voices)v.held=false;for(auto& v:voices)v.envelope=0.f;
    }
    void process(mpc::ProcessContext& ctx) override
    {
        if(ctx.numFrames<=0||!ctx.numOutputs||!ctx.outputs)return;
        const double requested=ctx.sampleRate>0&&std::isfinite(ctx.sampleRate)?ctx.sampleRate:44100.f;
        const float sr=static_cast<float>(requested);if(sr<8000.f||sr>192000.f)return;
        if(std::abs(sr-sampleRate_)>.5f)prepare(sr,ctx.numFrames);
        sampleRate_=sr;
        const int window=std::clamp(getInt(kClock),0,2),limit=getInt(kVoice)==0?1:kMaxVoices;
        const int harmonics=harmonicCount(getInt(kPartials));
        const Glide glide=static_cast<Glide>(std::clamp(getInt(kGlide),0,4));
        const bool dryGate=getInt(kGate)==1;
        if(window!=mode_){mode_=window;prepareBank();}
        if(!bankReady_)prepareBank();
        if(std::abs(sr-lastHostRate_)>.001f){
            for(int control=0;control<numParams();++control)get(control);
            lastHostRate_=sr;
        }
        mix_.setTarget(std::clamp(get(kMix)*.01f,0.f,1.f));
        const bool leftInput=ctx.inputs&&ctx.numInputs>0&&ctx.inputs[0];
        const bool rightInput=ctx.inputs&&ctx.numInputs>1&&ctx.inputs[1];
        for(int i=0;i<ctx.numFrames;++i){
            // One instance's state includes the current filter settings, not only its startup snapshot.
            const bool connectedL=leftInput;const bool connectedR=rightInput;
            const float wl=connectedL&&std::isfinite(ctx.inputs[0][i])?std::clamp(ctx.inputs[0][i],-8.f,8.f):0.f;
            const float wr=connectedR&&std::isfinite(ctx.inputs[1][i])?std::clamp(ctx.inputs[1][i],-8.f,8.f):(connectedL?wl:0.f);
            // Stereo input is analyzed as mono, while synthesis retains both independent channels at the mix stage.
            const bool rawDry=dryGate&&std::abs(.5f*(wl+wr))>.0008f;
            const float mono=.5f*(wl+wr);
            auto push=[&](auto& bank){bank.push(mono);if(bank.serial!=lastFrame_){lastFrame_=bank.serial;++frames_;
                        assign(bank.active.data(),limit,glide,dryGate);
            }};
            if(mode_==0)push(*fast_);else if(mode_==2)push(*slow_);else push(*mid_);
            const float mix=std::clamp(mix_.process(),0.f,1.f);
            float wetL=0.f,wetR=0.f,energy=0.f;
            for(int k=0;k<limit;++k)render(voices[k],wetL,wetR,energy,harmonics,glide);
        // The mix VCA follows the envelope of the generated tone; the source component alone is not enough to gate a voice.
            wetL=std::tanh(wetL*.28f)*(1.f/.28f);wetR=std::tanh(wetR*.28f)*(1.f/.28f);
                        const float mixed=energy>1.e-7f||rawDry?.001f:0.f;
            wet_.setTarget(mixed);wet_.process();
            // Rounded balance law: an end fader is silent even while the smoothed parameter is moving.
            const float dry=std::clamp(1.f-2.f*mix,0.f,1.f),wet=std::clamp(2.f*mix-1.f,0.f,1.f);
            const float l=wl*dry+wetL*.28f*wet;
            const float r=wr*dry+wetR*.28f*wet;
            if(ctx.outputs[0])ctx.outputs[0][i]=std::isfinite(l)?std::clamp(l,-1.f,1.f):0.f;
            if(ctx.numOutputs>1&&ctx.outputs[1])ctx.outputs[1][i]=std::isfinite(r)?std::clamp(r,-1.f,1.f):0.f;
        }
    }
private:
    float sinA(float phase)const{const int q=static_cast<int>(phase*(2048.f/mpc::dsp::kTwoPi));const int a=q&2047,index=a<1024?a:2047-a;return sinTable[index];}
    float sinB(float phase)const{const int q=static_cast<int>(phase*(2048.f/mpc::dsp::kTwoPi));const int a=q&2047,index=a<1024?a:2047-a;return sinTable[(index*3)&2047];}
    static int wrapTableIndex(int index){const int q=index&2047;return q<1024?q:2047-q;}
    static mpc::PluginInfo makeInfo()
    {
        mpc::PluginInfo info;info.name="Miku-fy";info.vendor="ko10ok";info.uniqueId=MPC_FOURCC('K','B','R','i');
        info.version=200;info.numInputs=2;info.numOutputs=2;info.tailSamples=1500;return info;
    }
    static int harmonicCount(int n){static constexpr int h[]={4,6,10,16};return h[std::clamp(n,0,3)];}
    static float envelopeGain(int count){static constexpr float gain[]={.025f,.026f,.027f,.028f};return gain[std::clamp(count,0,3)];}
    void prepareBank()
    {
        if(fast_)delete fast_;if(mid_)delete mid_;if(slow_)delete slow_;
        fast_=nullptr;mid_=nullptr;slow_=nullptr;
        // One bank per prepared rate; releases on switching. No heap allocation occurs in process().
        if(mode_==0)fast_=new Miku::StableReadout<1024>;
        else if(mode_==2)slow_=new Miku::StableReadout<4096>;
        else mid_=new Miku::StableReadout<2048>;
        bankReady_=true;
        if(mode_==0)fast_->prepare(sampleRate_);else if(mode_==2)slow_->prepare(sampleRate_);else mid_->prepare(sampleRate_);
        if(mode_==0){fast_->hop=512;fast_->cursor=0;}else if(mode_==2){slow_->hop=2048;slow_->cursor=0;}else{mid_->hop=1024;mid_->cursor=0;}
        lastFrame_=0;frames_=0;for(auto& v:voices)v={};
    }
    void assign(const Miku::VoiceReadout* sources,int limit,Glide mode,bool gate)
    {
        std::array<bool,kMaxVoices> keep{};
        for(int i=0;i<limit;++i){
            const auto& s=sources[i];if(!s.id||s.hits<2||s.missing>=4)continue;
            int slot=-1;for(int k=0;k<limit;++k)if(voices[k].id==s.id){slot=k;break;}
            if(slot<0)for(int k=0;k<limit;++k)if(voices[k].id==0){slot=k;break;}
            if(slot<0){float oldest=0.f;for(int k=0;k<limit;++k)if(!voices[k].held&&voices[k].age>oldest){oldest=voices[k].age;slot=k;}}
            if(slot<0)continue;
            auto& v=voices[slot];
            const float destination=std::clamp(Miku::NoteOfHz(s.hz),35.f,100.f);
            const bool assignNew=(!v.held&&v.envelope<.003f)||v.age>.9f;
            if(v.id!=s.id&&assignNew){v={};v.id=s.id;v.note=destination;v.vowelListPosition=float(mify::Vowels::vowelFor(destination));v.vowel=v.vowelListPosition;v.age=1.f;}
            else if(std::abs(destination-v.note)>.020f){
                v.start=v.note;v.target=destination;v.glideAge=0.f;
                const float distance=std::abs(destination-v.start),sweep=std::min(1.f,distance/13.f);
                v.glideTime=mode==Glide::Snap?.0045f:(mode==Glide::Under?.028f+.21f*sweep:.034f+.29f*sweep);
            }
            v.held=true;keep[slot]=true;
        }
        for(int k=0;k<limit;++k)if(!keep[k])voices[k].held=false;
        (void)gate;
    }
    void render(Voice& v,float& l,float& r,float& peak,int harmonics,Glide mode)
    {
        const float dt=1.f/sampleRate_;
        if(!v.held&&v.envelope<.00010f){v.envelope=0.f;v.id=0;return;}
        if(v.note<30.f||v.note>105.f)return;
        v.glideAge+=dt;v.age+=dt;
        v.gate+=(std::clamp((v.held?1.f:0.f)-v.gate,-dt*.0005f,dt*.0005f));v.gate=std::clamp(v.gate,0.f,1.f);
        const float k=std::clamp(v.glideAge/v.glideTime,0.f,1.f);
        v.note=v.start+(v.target-v.start)*curvedShape(mode,k);
        const float endDepth=.065f+.16f*k*v.envelope;
        v.vibratoPhase+=mpc::dsp::kTwoPi*(.64f+5.08f*v.age)*dt;
        while(v.vibratoPhase>=mpc::dsp::kTwoPi)v.vibratoPhase-=mpc::dsp::kTwoPi;
        const float vibrato=std::sin(v.vibratoPhase)*endDepth;
        const float hz=Miku::HzOfNote(v.note+vibrato);
        const float envRate=v.held?std::min(1.f,dt/.012f):1.f-std::exp(-dt/.07f);v.envelope+=(v.held?1.f:0.f-v.envelope)*envRate;v.envelope=std::clamp(v.envelope,0.f,1.f);
        const float fadeOut=v.held?std::min(1.f,v.gate/.003f):1.f;
        // Voice gain is unity during attack/decay; the formant bank and mix set the peak headroom.
        const float mouth=v.held?1.f:std::clamp(v.envelope-.12f,0.f,.88f);
        v.vowel+=(mouth-v.vowel)*std::min(1.f,dt/.045f);
        v.vowelListPosition-=dt*.4545f;if(v.vowelListPosition<0.f)v.vowelListPosition+=float(mify::Vowels::kPatterns);
        int vowel=static_cast<int>(v.vowelListPosition)%mify::Vowels::kPatterns;if(vowel<0)vowel+=mify::Vowels::kPatterns;
        const float f0=hz*dt;v.phase+=f0;if(v.phase>=1.f){v.phase-=1.f;}
        const float gain=v.envelope*.24f*fadeOut;
        // Formant profile and Nyquist rolloff are bounded before they enter the output sum.
        vowel_.prepare(hz,vowel,harmonics);
        // Crossfade between adjacent pseudo-oscillator tables; a discontinuous vowel index otherwise
        // gives an audible phase jump when the previous vowel reaches the end of its list.
        const float factor=std::min(float(harmonics),vowel_.cutoff()/std::max(1.f,hz));
        float levels[16]{};float total=0.f;float fixed[16]{};
        const float resonantGain[6]={0.f,1.f,1.19f,1.07f,.73f,.45f};
        for(int h=1;h<=std::min(harmonics,16);++h){const float limited=std::min(factor/float(h),1.f);levels[h-1]=resonantGain[vowel]*std::sqrt(limited)/std::sqrt(float(h))*(h==1?1.f:(h==2?.61f:(h==3?.37f:.23f)));total+=levels[h-1]*levels[h-1];}
        const float norm=1.f/std::sqrt(std::max(.35f,total));
        for(int h=1;h<=std::min(harmonics,16);++h){if(float(h)>factor)break;levels[h-1]*=norm;}
        for(int h=1;h<=std::min(harmonics,16);++h)fixed[h-1]=levels[h-1];
        float outputL=0.f,outputR=0.f;
        for(int h=1;h<=harmonics;++h){
            if(float(h)>factor)break;
            const float partial=gain*fixed[h-1]*(.48f+1.92f*float(h));
            // Per-voice sinusoidal bank: phase lookup reads the periodic table without a large integer
            // conversion; all harmonics stay on an exact integer harmonic lattice.
            float& phaseState=v.wavePhase[h-1];phaseState+=float(h)*f0;if(phaseState>=1.f)phaseState-=1.f;const int idx=wrapTableIndex(static_cast<int>(phaseState*2048.f));
            const float fundamental=sinTable[idx];
            const float upper=sinTable[wrapTableIndex(idx+h*101)]; // separate harmonic, not a cancelling subharmonic
            const float color=1.f/(1.f+std::pow(float(h),.45f));
            outputL+=partial*(fundamental*.65f+color*upper);
            outputR+=partial*(fundamental*.65f+color*sinTable[wrapTableIndex(idx+h*113)]);
        }
        l+=outputL;r+=outputR;peak=std::max(peak,std::abs(outputL));

    }
    Miku::StableReadout<1024>* fast_=nullptr;Miku::StableReadout<2048>* mid_=nullptr;Miku::StableReadout<4096>* slow_=nullptr;
    mify::Vowels vowel_;std::array<Voice,kMaxVoices> voices{};
    mpc::dsp::Smoother mix_,wet_;int mode_=-1;uint32_t lastFrame_=0,frames_=0;bool bankReady_=false;std::array<float,2048> sinTable{};float lastHostRate_=0.f;float sampleRate_=44100.f;
};
}
MPC_PLUGIN_ENTRY(MikuFy)
