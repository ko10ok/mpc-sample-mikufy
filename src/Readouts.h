// Miku-fy original MIT. Stable tracked harmonic peaks from a single small STFT.
#ifndef MIKU_FY_STABLE_READOUT_H
#define MIKU_FY_STABLE_READOUT_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace Miku {
constexpr float tau=6.283185307179586f;
inline float HzOfNote(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
inline float NoteOfHz(float hz){return 69.f+12.f*std::log2(std::max(1.f,hz)/440.f);}
struct VoiceReadout {float hz=440.f,confidence=0.f;int hits=0,missing=0;uint32_t id=0;};
template<int N> class StableReadout
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kSlots=8,kCandidates=18;
    std::array<float,N> samples{},window{},co{},si{},re{},im{},r2{},i2{},power{};
    std::array<float,kCandidates> peakHz{},peakAmp{};
    std::array<VoiceReadout,kSlots> active{};
    int cursor=0,hop=N/4,count=0,candidates=0;
    uint32_t serial=0,nextId=1;
    float rate=44100.f;
    StableReadout(){prepare(rate);}
    void reset(){samples.fill(0.f);re.fill(0.f);im.fill(0.f);power.fill(0.f);active.fill({});cursor=count=candidates=serial=0;nextId=1;}
    void prepare(float sr)
    {
        rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int k=0;k<N/2;++k){const float a=tau*float(k)/float(N);co[k]=std::cos(a);si[k]=std::sin(-a);}
        for(int j=0;j<N;++j)window[j]=.5f-.5f*std::cos(tau*float(j)/float(N));
        reset();
    }
    void push(float x){samples[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;++cursor;if(cursor==N)cursor=0;if(cursor==0)analyze();}
    void analyze()
    {
        ++serial;candidates=0;float maxPower=0.f;
        for(int j=0;j<N;++j){re[j]=samples[(j+cursor)&(N-1)]*window[j];im[j]=0.f;}
        // Exact normalized half-spectrum reference: correctness first, only once per hop and not per harmonic.
        // The returned FFT version will be enabled after a direct coefficient-by-coefficient comparison.
        r2.fill(0.f);i2.fill(0.f);
        for(int j=0;j<N;++j){int q=0;for(int b=0;b<32-__builtin_clz(unsigned(N-1));++b)q=(q<<1)|((j>>b)&1);r2[q]=re[j];}
        re=r2;im=i2;
        for(int len=2;len<=N;len<<=1){const int half=len/2,stride=N/len;
            for(int start=0;start<N;start+=len)for(int j=0;j<half;++j){const int a=start+j,b=a+half;const float c=co[j*stride],s=si[j*stride],x=re[b],y=im[b],rr=x*c-y*s,ii=x*s+y*c;
                const float sumR=re[a]+rr,sumI=im[a]+ii,minusR=re[a]-rr,minusI=im[a]-ii;
                r2[a]=sumR;i2[a]=sumI;r2[b]=minusR;i2[b]=minusI;
            }
            re=r2;im=i2;
        }
        // Compute only the squared magnitude of each final bin; no output overwrites the working vectors.
        for(int k=0;k<=N/2;++k){power[k]=re[k]*re[k]+im[k]*im[k];maxPower=std::max(maxPower,power[k]);}
        analyzePeaks(maxPower);
    }
    float at(float hz)const
    {
        const float p=std::clamp(hz,0.f,float(N/2)-.01f)*float(N)/rate;const int k=static_cast<int>(p);
        return std::max(0.f,power[k]+(power[k+1]-power[k])*(p-float(k)));
    }
    void analyzePeaks(float maxPower)
    {
        std::array<VoiceReadout,kCandidates> found{};
        for(auto& p:peakHz)p=1.f;for(auto& p:peakAmp)p=0.f;
        if(!(maxPower>1e-8f)){active.fill({});count=0;return;}
        // Actual strongest spectral peaks after Hann window interpolation. Amplitude-calibrated score.
        for(int k=4;k<N/2-2&&candidates<kCandidates;++k){
            if(power[k]<=power[k-1]||power[k]<=power[k+1]||power[k]<maxPower*.0025f)continue;
            const float a=std::log(std::max(power[k-1],1.e-22f)),b=std::log(std::max(power[k],1.e-22f)),c=std::log(std::max(power[k+1],1.e-22f)),den=a-2.f*b+c;if(den>=-.0001f)continue;
            const float delta=std::clamp(.5f*(a-c)/den,-.49f,.49f);
            const float hz=(float(k)+delta)*rate/float(N);if(hz<55.f||hz>rate*.15f)continue;
            const float wl=.5f+.5f*std::cos(tau*delta/float(N));const float amp=std::sqrt(power[k]/float(N))/(.5f*wl*wl*wl*wl);
            bool duplicate=false;for(int j=0;j<candidates;++j)if(std::abs(peakHz[j]/hz-1.f)<.017f)duplicate=true;
            if(duplicate)continue;
            peakHz[candidates]=hz;peakAmp[candidates++]=amp;
        }
        for(int i=0;i<kCandidates;++i)found[i]={peakHz[i],std::clamp(peakAmp[i]*3.0f,0.f,1.f),0,0,0};
        // Preserve separately sustained octave doublings: a nearby main-lobe skirt is not an extra voice.
        for(int i=0;i<kCandidates;++i){const float a=found[i].confidence;if(a<=0.f)continue;
            // Energy at a harmonic must not make a weak neighbor a new sound. Same-octave/harmonic ambiguity
            // is discarded only when the neighbor is below the main lobe width or much weaker than its source.
            for(int j=0;j<kCandidates;++j)if(a>found[j].confidence&&found[j].hz>found[i].hz&&found[j].hz<found[i].hz+5.f*rate/float(N))found[j].confidence=0.f;
        }
        // Broadband noise has similar energy across many spectral positions. Reject it before assigning
        // periodic voices: a few prominent repeated spectral peaks must carry the measured energy.
        float totalPower=0.f;for(int k=0;k<N/2;++k)totalPower+=power[k];float topEnergy=0.f;
        for(int k=0;k<kCandidates;++k)if(peakAmp[k]>0.f){const float local=peakAmp[k]*peakAmp[k]*float(N)*.25f;if(local>topEnergy)topEnergy=local;}
        const float fraction=totalPower>0.f?topEnergy/totalPower:0.f;
        if(fraction<.12f||topEnergy<1.e-5f)found.fill({});
        // Link candidate peaks to stable IDs. Only repeat hits are admitted as sounds.
        std::array<bool,kCandidates> used{};std::array<VoiceReadout,kSlots> next{};int m=0;
        for(int i=0;i<kCandidates&&m<kSlots;++i)if(found[i].confidence>0.f){
            int match=-1;float gap=.72f;
            for(int k=0;k<kSlots;++k)if(active[k].id&&k<kCandidates&&!used[k]){const float d=std::abs(12.f*std::log2(found[i].hz/std::max(1.f,active[k].hz)));if(d<gap){gap=d;match=k;}}
            if(match<0)next[m++]={found[i].hz,found[i].confidence,1,0,0};
            else{const auto& old=active[match];const float blend=old.missing>0?.24f:.43f;next[m++]={old.hz+(found[i].hz-old.hz)*blend,old.confidence*.61f+found[i].confidence*.39f,old.hits+1,0,old.id};used[match]=true;}
        }
        for(int i=0;i<kSlots&&m<kSlots;++i)if(active[i].id&&!used[i]){next[m]=active[i];++next[m].missing;next[m].confidence*=.94f;++m;}
        for(int i=0;i<m;++i){
            if(next[i].id)continue;
            for(int k=0;k<kSlots;++k)if(active[k].id==0&&active[k].hits==1&&active[k].hz>1.f&&std::abs(12.f*std::log2(next[i].hz/active[k].hz))<.68f){
                next[i].id=nextId++;active[k].hits=0;break;
            }
        }
        active=next;for(int i=0;i<m&&i<kSlots;++i)if(active[i].hits==1&&active[i].id==0){for(int k=0;k<m;++k)if(active[k].id==0&&active[k].hits==0){active[k]=active[i];break;}}
        count=0;for(auto& a:active)if(a.id&&a.missing<4)++count;
    }
};
}
#endif
