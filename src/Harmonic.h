// Miku-fy original MIT: one shared STFT and robust harmonic pitch tracking.
// Peak-based harmonic product acts as a proposal generator. A harmonic-series score verifies
// support, with continuity associations and a short release for gliding sustained notes.
#ifndef MIKUFY_HARMONIC_H
#define MIKUFY_HARMONIC_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace mify {
constexpr float kTau=6.283185307179586f;
struct PitchTrack { float hz=440.f,confidence=0.f; int hits=0,missed=0; uint32_t id=0; };

template<int N>
class HarmonicTracker
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kMax=8,kLines=24;
    std::array<float,N> input{},tw{},twI{},real{},imag{},power{};
    std::array<PitchTrack,kMax> tracks{};
    int hop=N/4,cursor=0,period=0,count=0;
    uint32_t serial=0,nextId=1;
    float rate=44100.f;
    HarmonicTracker(){prepare(rate);}
    void prepare(float sr)
    {
        reset();rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int i=0;i<N/2;++i){const float a=kTau*float(i)/float(N);tw[i]=std::cos(a);twI[i]=std::sin(-a);}
    }
    void reset(){input.fill(0.f);real.fill(0.f);imag.fill(0.f);power.fill(0.f);tracks.fill({});cursor=period=serial=count=0;nextId=1;}
    static float midi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    static float hz(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
    float at(float f) const
    {
        const float pos=std::clamp(f,0.f,float(N/2)-.005f)*float(N)/rate;const int k=static_cast<int>(pos);
        return std::max(0.f,power[k]+(power[k+1]-power[k])*(pos-float(k)));
    }
    void push(float x)
    {
        input[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;if(++cursor>=N)cursor=0;
        if(++period>=hop){period=0;compute();}
    }
    void compute()
    {
        ++serial;
        for(int j=0;j<N;++j){real[j]=input[(cursor+j)&(N-1)]*(.5f-.5f*std::cos(kTau*float(j)/float(N)));imag[j]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(real[i],real[j]);std::swap(imag[i],imag[j]);}}
        for(int len=2;len<=N;len<<=1){
            const int half=len/2;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){
                const int a=j+k,b=a+half;const float c=tw[k],s=twI[k],ar=real[a],ai=imag[a],r=real[b],i0=imag[b],rr=r*c-i0*s,ii=r*s+i0*c;
                real[a]=ar+rr;imag[a]=ai+ii;real[b]=ar-rr;imag[b]=ai-ii;
            }
        }
        float floor=0;float maxbins=0;
        for(int k=0;k<=N/2;++k){power[k]=real[k]*real[k]+imag[k]*imag[k];if(k>2)maxbins=std::max(maxbins,power[k]);}
        if(maxbins<1.e-9f||maxbins!=maxbins)return;
        floor=maxbins*.00010f;
        // HPS scores integer multiples in the same power spectrum. Find local candidate maxima at
        // 1/16-semitone steps in its log response, then track only candidates with established support.
        std::array<PitchTrack,kMax> found{};int foundN=0;
        for(int i=28*16;i<=103*16;++i){
            const float n=float(i)/16.f,hz0=hz(n);if(hz0>rate*.145f)break;
            float score=0;
            for(int h=1;h<=5;++h){const float v=std::max(0.f,at(hz0*float(h))-floor);score+=std::pow(v,.65f)*std::pow(float(h),-.62f);}
            score/=std::pow(std::max(0.f,at(hz0)-floor)+1.e-10f,.65f);
            const float relative=std::sqrt(std::max(0.f,at(hz0)-floor)/maxbins);
            score*=relative;const float conf=std::clamp(score*.85f,0.f,1.f);
            if(conf<.022f)continue;
            if(foundN>0&&std::abs(midi(found[foundN-1].hz)-n)<.25f){if(conf>found[foundN-1].confidence)found[foundN-1]={hz0,conf,1,0,0};continue;}
            if(foundN<kMax)found[foundN++]={hz0,conf,1,0,0};
        }
        if(foundN==0)return;
        std::sort(found.begin(),found.begin()+foundN,[](const auto& a,const auto& b){return a.confidence>b.confidence;});
        std::array<PitchTrack,kMax> next{};std::array<bool,kMax> used{};int nextN=0;
        for(int i=0;i<foundN;++i){
            int match=-1;float best=.67f;
            for(int k=0;k<kMax;++k)if(tracks[k].id&&!used[k]){const float d=std::abs(midi(tracks[k].hz)-midi(found[i].hz));if(d<best){best=d;match=k;}}
            if(match<0)next[nextN++]={found[i].hz,found[i].confidence,1,0,++nextId};
            else{const auto& old=tracks[match];next[nextN++]={old.hz*.74f+found[i].hz*.26f,old.confidence*.67f+found[i].confidence*.33f,old.hits+1,0,old.id};used[match]=true;}
        }
        for(int k=0;k<kMax&&nextN<kMax;++k)if(tracks[k].id&&!used[k]&&tracks[k].missed<2){next[nextN]=tracks[k];++next[nextN].missed;next[nextN].confidence*=.93f;++nextN;}
        tracks=next;count=0;
        for(const auto& t:tracks)if(t.id&&t.hits>=2&&t.missed<2)++count;
    }
};
}
#endif
