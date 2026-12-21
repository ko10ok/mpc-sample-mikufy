// Miku-fy original MIT spectral fundamental identifier, optimized for bounded embedded DSP.
// HPS suggests candidates; a phase-blind harmonic-amplitude estimator scores them; one-to-one
// association holds identity over time. This estimates sounding pitches, not fully separates timbres.
#ifndef MIKUFY_UNIFIED_PITCH_H
#define MIKUFY_UNIFIED_PITCH_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace mify {
constexpr float TAU=6.283185307179586f;
constexpr int kMaxPitches=8;
struct Sound { float hz=440.f, confidence=0.f; int hits=0, missing=0; uint32_t id=0; };
struct SpectralPeak { float hz=0.f, magnitude=0.f; };

template<int N>
class PitchBank
{
    static_assert(N==1024 || N==2048 || N==4096);
public:
    std::array<float,N> tw{},twSine{},window{},input{},re{},im{},power{};
    std::array<SpectralPeak,16> peaks{};
    std::array<Sound,kMaxPitches> sounds{};
    float sampleRate=44100.f, noiseFloor=1.e-10f;
    int hop=N/4,cursor=0,received=0,peakCount=0;
    uint32_t epoch=0,nextId=1;
    PitchBank(){prepare(sampleRate);}
    void prepare(float sr)
    {
        reset();sampleRate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int j=0;j<N;++j)window[j]=.5f-.5f*std::cos(TAU*float(j)/float(N));
        for(int k=0;k<N/2;++k){tw[k]=std::cos(TAU*float(k)/float(N));twSine[k]=std::sin(TAU*float(k)/float(N));}
        constexpr float scale=.5f/(3.f/8.f*float(N));
        for(int j=0;j<N;++j)window[j]*=scale;
    }
    void reset(){input.fill(0.f);re.fill(0.f);im.fill(0.f);power.fill(0.f);cursor=received=epoch=0;nextId=1;sounds.fill({});peakCount=0;}
    static float Hz(float note){return 440.f*std::exp2((std::clamp(note,28.f,104.f)-69.f)/12.f);}
    static float Midi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    float at(float hz)const
    {
        const float bin=std::clamp(hz,0.f,float(N/2)-.01f)*float(N)/sampleRate;const int i=static_cast<int>(bin);
        return power[i]+(power[i+1]-power[i])*(bin-float(i));
    }
    void push(float x)
    {
        input[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;
        if(++cursor>=N)cursor=0;
        if(++received>=hop){received=0;compute();}
    }
    float harmonicEvidence(float f0,float f1,float f2,float f3) const
    {
        // Log-compressed magnitudes with a fundamental preference, stable against octave errors.
        const float a=at(f0),b=at(f1),c=at(f2),d=at(f3),e=at(f0*.5f);
        return std::sqrt(a)+.40f*std::sqrt(b)+.23f*std::sqrt(c)+.12f*std::sqrt(d)-.54f*std::sqrt(e);
    }
    void compute()
    {
        ++epoch;
        for(int i=0;i<N;++i){re[i]=input[(cursor+i)&(N-1)]*window[i];im[i]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(re[i],re[j]);std::swap(im[i],im[j]);}}
        for(int len=2;len<=N;len<<=1){
            const int half=len/2;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){
                const float c=tw[k],s=twSine[k];const int a=j+k,b=a+half;
                const float ar=re[a],ai=im[a],r=re[b],i0=im[b],rr=r*c-i0*s,ii=r*s+i0*c;
                re[a]=ar+rr;im[a]=ai+ii;re[b]=ar-rr;im[b]=ai-ii;
            }
        }
        float total=0.f,largest=0.f;
        for(int k=0;k<=N/2;++k){power[k]=re[k]*re[k]+im[k]*im[k];total+=power[k];if(k>2)largest=std::max(largest,power[k]);}
        if(total<1.e-9f||largest<1.e-7f)return;
        noiseFloor=largest*3.e-5f;
        peakCount=0;
        for(int k=2;k<=N/2-2;++k){
            if(power[k]<=power[k-1]||power[k]<=power[k+1]||power[k]<noiseFloor)continue;
            const float a=std::log(std::max(power[k-1],1.e-22f)),b=std::log(std::max(power[k],1.e-22f)),c=std::log(std::max(power[k+1],1.e-22f));
            const float d=a-2.f*b+c,offset=d<-.00001f?std::clamp(.5f*(a-c)/d,-.49f,.49f):0.f;
            const float hz=(float(k)+offset)*sampleRate/float(N);
            if(hz<40.f||hz>sampleRate*.21f)continue;
            if(peakCount<16)peaks[peakCount++]={hz,std::sqrt(std::max(0.f,power[k]-noiseFloor))};
        }
        if(peakCount==0)return;
        std::array<Sound,kMaxPitches> fresh{};
        for(int i=0;i<peakCount;++i){
            const float f=peaks[i].hz,n=Midi(f);if(n<28.f||n>103.f)continue;
            if(std::any_of(fresh.begin(),fresh.begin()+std::min(i,kMaxPitches),[&](const Sound& p){return p.id&&std::abs(Midi(p.hz)-n)<.62f;}))continue;
            const float score=harmonicEvidence(f,f*2.f,f*3.f,f*4.f);
            if(peakCount<16){} // all proposals are derived from the same FFT, not independent samples.
            if(score<0.017f)continue;
            if(peakCount>0){int pos=std::min(i,kMaxPitches-1);for(int j=0;j<kMaxPitches;++j)if(fresh[j].id==0){pos=j;break;}fresh[pos]={f,std::min(1.f,score*.86f),1,0,0};}
        }
        std::array<bool,kMaxPitches> used{};
        for(int i=0;i<kMaxPitches;++i)if(fresh[i].id){
            float best=.63f;int match=-1;
            for(int k=0;k<kMaxPitches;++k)if(sounds[k].id&&!used[k]){
                const float distance=std::abs(Midi(sounds[k].hz)-Midi(fresh[i].hz));if(distance<best){best=distance;match=k;}
            }
            const uint32_t id=match>=0?sounds[match].id:++nextId;
            if(match>=0){used[match]=true;fresh[i].hits=sounds[match].hits+1;fresh[i].confidence=.61f*fresh[i].confidence+.39f*sounds[match].confidence;fresh[i].hz=.78f*sounds[match].hz+.22f*fresh[i].hz;}
            fresh[i].id=id;
        }
        std::array<Sound,kMaxPitches> next{};
        int n=0;
        for(int i=0;i<kMaxPitches;++i)if(fresh[i].id&&n<kMaxPitches)next[n++]=fresh[i];
        for(int i=0;i<kMaxPitches;++i)if(sounds[i].id&&!used[i]&&n<kMaxPitches){
            // Missing harmonic support does not immediately murder an established vibrato/glide hypothesis.
            next[n]=sounds[i];++next[n].missing;next[n].confidence*=.92f;++n;
        }
        sounds=next;
    }
};
}
#endif
