// Miku-fy original MIT harmonic scoring. Raw bins from one bounded STFT and local harmonic
// scores (not a forced note grid); peak association only follows confirmed sources.
#ifndef MIKUFY_PITCH_METERS_H
#define MIKUFY_PITCH_METERS_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace mify {
constexpr float kSix=6.283185307179586f;
struct Sound {float hz=440.f,confidence=0.f;int hits=0,miss=0;uint32_t id=0;};
template<int N> class PitchMeters
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kSlots=8;
    std::array<float,N> samples{},win{},re{},im{},tw{},twI{},power{};
    std::array<Sound,kSlots> sounds{};
    int hop=N/4,cursor=0,ready=0,count=0;
    uint32_t serial=0,nextId=1;
    float rate=44100.f;
    PitchMeters(){prepare(rate);}
    void reset(){samples.fill(0.f);win.fill(0.f);re.fill(0.f);im.fill(0.f);power.fill(0.f);sounds.fill({});cursor=ready=serial=count=0;nextId=1;}
    void prepare(float sr)
    {
        reset();rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int j=0;j<N;++j){win[j]=.5f-.5f*std::cos(kSix*float(j)/float(N));if(j<N/2){tw[j]=std::cos(kSix*float(j)/float(N));twI[j]=std::sin(-kSix*float(j)/float(N));}}
    }
    static float hz(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
    static float midi(float f){return 69.f+12.f*std::log2(std::max(f,1.f)/440.f);}
    float at(float f)const
    {
        const float p=std::clamp(f,0.f,float(N/2)-.01f)*float(N)/rate;const int i=static_cast<int>(p);
        return std::max(0.f,power[i]+(power[i+1]-power[i])*(p-float(i)));
    }
    void push(float x)
    {
        samples[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;if(++cursor>=N)cursor=0;
        if(++ready>=hop){ready=0;compute();}
    }
    void compute()
    {
        ++serial;
        for(int i=0;i<N;++i){re[i]=samples[(cursor+i)&(N-1)]*win[i];im[i]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(re[i],re[j]);std::swap(im[i],im[j]);}}
        for(int len=2;len<=N;len<<=1){const int half=len/2;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){const int a=j+k,b=a+half;const float c=tw[k],s=twI[k],rr=re[b]*c-im[b]*s,ii=re[b]*s+im[b]*c;const float ar=re[a],ai=im[a];re[b]=ar-rr;im[b]=ai-ii;re[a]=ar+rr;im[a]=ai+ii;}
        }
        float max=0.f;
        for(int k=0;k<=N/2;++k){power[k]=re[k]*re[k]+im[k]*im[k];if(k>2)max=std::max(max,power[k]);}
        if(max<1.e-8f||!std::isfinite(max))return;
        // Find local maxima and their harmonic-product response. No fixed FFT bin is declared to be a note.
        std::array<Sound,kSlots> found{};int foundN=0;
        constexpr int kRate=8;constexpr float freqs[]={.55f,.65f,.50f,.37f,.25f,.16f}; // harmonic product weights
        const float noise=max*3.e-4f;
        for(int bin=4;bin<N/2-2;++bin){
            if(power[bin]<=power[bin-1]||power[bin]<=power[bin+1]||power[bin]<noise)continue;
            const float a=std::log(std::max(power[bin-1],1.e-22f)),b=std::log(std::max(power[bin],1.e-22f)),c=std::log(std::max(power[bin+1],1.e-22f)),den=a-2*b+c;
            const float delta=den<-.0001f?std::clamp(.5f*(a-c)/den,-.49f,.49f):0.f;
            const float f=(float(bin)+delta)*rate/float(N);
            if(f>rate*.15f)continue;
            const float n=midi(f);if(n<28.f||n>103.f)continue;
            if(foundN>0&&std::abs(midi(found[foundN-1].hz)-n)<.27f)continue;
            float score=0.f,norm=0.f;
            for(int h=1;h<=6;++h){const float hz=f*float(h);if(hz>rate*.24f)break;const float val=std::max(0.f,power[bin*h]-noise);score+=std::pow(val,.25f)*freqs[h-1];norm+=freqs[h-1];}
            const float confidence=score/norm/std::pow(std::max(0.f,power[bin]),.25f);
            const float amplitude=std::sqrt(std::max(0.f,power[bin]-noise)*16.f/float(N*N)); // RMS-normalized, amplitude-independent of buffer size
            const float c2=std::clamp(std::sqrt(amplitude)*confidence*.62f,0.f,1.f);
            if(c2<.052f)continue;
            found[foundN++]={f,c2,1,0,0};if(foundN==kSlots)break;
        }
        std::sort(found.begin(),found.begin()+foundN,[](const auto& a,const auto& b){return a.confidence>b.confidence;});
        std::array<Sound,kSlots> next{};std::array<bool,kSlots> used{};int n=0;
        for(int i=0;i<foundN;++i){int mat=-1;float dist=.47f;
            for(int k=0;k<kSlots;++k)if(sounds[k].id&&!used[k]){const float d=std::abs(midi(sounds[k].hz)-midi(found[i].hz));if(d<dist){dist=d;mat=k;}}
            if(mat<0)next[n++]={found[i].hz,found[i].confidence,1,0,++nextId};
            else{const auto& old=sounds[mat];next[n++]={found[i].hz,old.confidence*.69f+found[i].confidence*.31f,old.hits+1,0,old.id};used[mat]=true;}
        }
        for(int k=0;k<kSlots&&n<kSlots;++k)if(sounds[k].id&&!used[k]&&sounds[k].miss<1){next[n]=sounds[k];++next[n].miss;next[n].confidence*=.96f;++n;}
        sounds=next;count=0;for(const auto& s:sounds)if(s.id&&s.hits>=2&&s.miss<2)++count;
        (void)kRate;
    }
};
}
#endif
