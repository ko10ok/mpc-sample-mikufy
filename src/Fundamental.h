// Miku-fy original MIT spectral fundamental tracker.
// FFT/HPS only proposes fundamentals. Residual harmonic templates support them, and temporal
// association uses pitch continuity so strong overtones do not become duplicate voices.
#ifndef MIKUFY_FUNDAMENTAL_H
#define MIKUFY_FUNDAMENTAL_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace mify {
constexpr float kTau = 6.283185307179586f;
struct TrackedPitch { float hz = 440.f, confidence = 0.f; int hits = 0, missing = 0; uint32_t id = 0; };
struct PPeak { float hz = 0.f, power = 0.f; };

template<int N>
class HarmonicTracker
{
    static_assert(N==1024 || N==2048 || N==4096);
public:
    static constexpr int kSlots=8;
    std::array<float,N> window{}, tw{}, twi{}, input{};
    std::array<float,N> re{},im{},p{};
    std::array<TrackedPitch,kSlots> tracks{};
    std::array<PPeak,12> peaks{};
    float rate=44100.f;
    int hop=N/4, write=0, available=0, peakCount=0;
    uint32_t serial=0,nextId=1;
    HarmonicTracker(){prepare(rate);}
    void prepare(float sr)
    {
        rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int j=0;j<N;++j)window[j]=.5f-.5f*std::cos(kTau*float(j)/float(N));
        constexpr float scale=.5f/.375f/float(N); // Hann: RMS-normalized power of a unit amplitude sinusoid = 1.
        for(int j=0;j<N;++j)window[j]*=scale;
        for(int j=0;j<N/2;++j){tw[j]=std::cos(kTau*float(j)/float(N));twi[j]=std::sin(-kTau*float(j)/float(N));}
        ready();
    }
    void ready(){input.fill(.0f);re.fill(.0f);im.fill(.0f);p.fill(.0f);tracks.fill({});write=available=peakCount=0;serial=0;nextId=1;}
    void reset(){ready();}
    static float midi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    static float noteHz(float note){return 440.f*std::exp2((std::clamp(note,20.f,110.f)-69.f)/12.f);}
    float at(float hz)const
    {
        const float b=std::clamp(hz,0.f,float(N/2)-.005f)*float(N)/rate;
        const int k=static_cast<int>(b);return std::max(0.f,p[k]+(p[k+1]-p[k])*(b-float(k)));
    }
    void push(float x)
    {
        input[write]=std::isfinite(x)?std::clamp(x,-8.f,8.f):.0f;
        if(++write>=N)write=0;
        if(++available>=hop){available=0;compute();}
    }
    void compute()
    {
        ++serial;peakCount=0;peaks.fill({});
        for(int i=0;i<N;++i){const float v=input[(write+i)&(N-1)];re[i]=v*window[i];im[i]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(re[i],re[j]);std::swap(im[i],im[j]);}}
        for(int len=2;len<=N;len<<=1){
            const int half=len/2;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){
                const float c=tw[k],s=twi[k];const int a=j+k,b=a+half;
                const float ar=re[a],ai=im[a],rr=re[b]*c-im[b]*s,ii=re[b]*s+im[b]*c;
                re[a]=ar+rr;im[a]=ai+ii;re[b]=ar-rr;im[b]=ai-ii;
            }
        }
        float total=0.f,strongest=0.f;
        for(int k=0;k<=N/2;++k){p[k]=re[k]*re[k]+im[k]*im[k];total+=p[k];if(k>2)strongest=std::max(strongest,p[k]);}
        const float floor=total*1.e-5f;
        if(total<1.e-7f||strongest<floor*6.f)return;
        // Peaks above normalized threshold; absolute energy is used only for gate, not spectral ratios.
        // PSD is obtained from one reusable FFT and split into harmonic templates, never samples per source.
        for(int k=3;k<N/2-1&&peakCount<12;++k){
            if(p[k]<=p[k-1]||p[k]<=p[k+1]||p[k]<floor)continue;
            const float hz=k*rate/float(N),note=midi(hz);
            if(note<27.f||note>104.f)continue;
            float a=std::max(p[k-1],1.e-15f),b=std::max(p[k],1.e-15f),c=std::max(p[k+1],1.e-15f);
            const float lnA=std::log(a),lnB=std::log(b),lnC=std::log(c),den=lnA-2.f*lnB+lnC;
            const float d=den<-.0001f?std::clamp(.5f*(lnA-lnC)/den,-.49f,.49f):0.f;
            peaks[peakCount++]={(float(k)+d)*rate/float(N),p[k]-floor};
        }
        if(peakCount==0)return;
        std::array<TrackedPitch,kSlots> proposed{};
        int nProposals=0;
        for(int t=0;t<kSlots;++t){
            float bestScore=0.f,bestHz=0.f;
            for(int candidate=0;candidate<peakCount;++candidate){
                const float hz=peaks[candidate].hz,n=midi(hz);
                if(n<28.f||n>103.f||hz>rate*.16f)continue;
                bool taken=false;for(int j=0;j<nProposals;++j)if(std::abs(midi(proposed[j].hz)-n)<.46f)taken=true;
                if(taken)continue;
                // HPS magnitude-sum: harmonic series, not loudest single peak.
                float score=0.f;
                for(int h=1;h<=5&&hz*float(h)<rate*.225f;++h){
                    const float line=std::sqrt(std::max(0.f,at(hz*float(h))-floor*.25f)),wt=1.f/(.68f+.32f*float(h));
                    score+=(h==1?.65f:1.f)*line*wt;
                }
                score/=.635f;
                if(score>bestScore){bestScore=score;bestHz=hz;}
            }
            if(bestHz<=0.f||bestScore<.022f)break;
            proposed[nProposals++]={bestHz,std::min(1.f,bestScore*.012f),1,0,0};
        }
        std::array<TrackedPitch,kSlots> next{};
        std::array<bool,kSlots> used{};
        for(int j=0;j<nProposals;++j){
            int index=-1;float minDist=.65f;
            for(int k=0;k<kSlots;++k)if(tracks[k].id&&!used[k]){
                const float d=std::abs(midi(tracks[k].hz)-midi(proposed[j].hz));if(d<minDist){minDist=d;index=k;}
            }
            if(index<0)next[j]={proposed[j].hz,proposed[j].confidence,1,0,++nextId};
            else{const auto& old=tracks[index];const float c=old.confidence*.63f+proposed[j].confidence*.37f;next[j]={old.hz*.67f+proposed[j].hz*.33f,c,old.hits+1,0,old.id};used[index]=true;}
        }
        int retained=nProposals;
        for(int k=0;k<kSlots;++k)if(tracks[k].id&&!used[k]&&tracks[k].missing<2&&retained<kSlots){
            next[retained]=tracks[k];++next[retained].missing;next[retained].confidence*=.95f;++retained;
        }
        tracks.fill({});for(int j=0;j<retained;++j)tracks[j]=next[j];
    }
};
}
#endif
