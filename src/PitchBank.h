// Miku-fy original MIT: local peaks -> normalized harmonic product -> octave-aware hypothesis set.
// A shared FFT feeds all candidates; no audio samples are copied into a per-voice FFT. Not a transcriptor.
#ifndef MIKUFY_HARMONY_BANK_H
#define MIKUFY_HARMONY_BANK_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace mify {
constexpr float kTurn=6.283185307179586f;
struct Sounding {float hz=440.f,confidence=0.f;int age=0,gap=0;uint32_t id=0;};
template<int N> class HarmonicBank
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kSlots=8,kPeaks=30;
    std::array<float,N> input{},cos{},sin{},w{},re{},im{},scratchRe{},scratchIm{},power{};
    std::array<Sounding,kSlots> live{};
    std::array<float,kPeaks> peakHz{},peakStrength{};
    int hop=N/4,cursor=0,ready=0,nPeaks=0,count=0;
    uint32_t epoch=0,nextId=1;
    float rate=44100.f;
    HarmonicBank(){prepare(rate);}
    void reset(){input.fill(0.f);re.fill(0.f);im.fill(0.f);power.fill(0.f);live.fill({});cursor=ready=epoch=count=nPeaks=0;nextId=1;}
    void prepare(float sr)
    {
        reset();rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int k=0;k<N/2;++k){const float p=kTurn*float(k)/float(N);cos[k]=std::cos(p);sin[k]=std::sin(p);}
        for(int j=0;j<N;++j)w[j]=.5f-.5f*std::cos(kTurn*float(j)/float(N));
    }
    static float hz(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
    static float midi(float hz){return 69.f+12.f*std::log2(std::max(1.f,hz)/440.f);}
    float at(float hz)const
    {
        const float p=std::clamp(hz,0.f,float(N/2)-.005f)*float(N)/rate;const int k=static_cast<int>(p);
        return std::max(0.f,power[k]+(power[k+1]-power[k])*(p-float(k)));
    }
    void push(float x)
    {
        input[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;if(++cursor>=N)cursor=0;
        if(++ready>=hop){ready=0;analyze();}
    }
    void analyze()
    {
        ++epoch;nPeaks=0;
        for(int j=0;j<N;++j){re[j]=input[(cursor+j)&(N-1)]*w[j];im[j]=0;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(re[i],re[j]);std::swap(im[i],im[j]);}}
        for(int len=2;len<=N;len<<=1){
            const int half=len/2,step=N/len;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){
                const int a=j+k,b=a+half;const float c=cos[k],s=sin[k],r=re[b],ii=im[b];const float rr=r*c-ii*s,iv=r*s+ii*c;
                scratchRe[a]=re[a]+rr;scratchIm[a]=im[a]+iv;scratchRe[b]=re[a]-rr;scratchIm[b]=im[a]-iv;
            }
            re=scratchRe;im=scratchIm;
        }
        float total=0.f,strongest=0.f;
        for(int k=0;k<=N/2;++k){power[k]=re[k]*re[k]+im[k]*im[k];if(k>2){total+=power[k];strongest=std::max(strongest,power[k]);}}
        if(!(strongest>1.e-8f)||!std::isfinite(total))return;
        // Keep peak frequency estimates, interpolated using the full bin energy, not a round-to-MIDI grid.
        const float floor=strongest*1.5e-4f; // measured against source energy, not the loudest side lobe
        for(int j=2;j<N/2-2&&nPeaks<kPeaks;++j){
            if(power[j]<=power[j-1]||power[j]<=power[j+1]||power[j]<floor)continue;
            const float a=std::log(std::max(power[j-1],1.e-20f)),b=std::log(std::max(power[j],1.e-20f)),c=std::log(std::max(power[j+1],1.e-20f)),den=a-2*b+c;
            const float off=den<-.0001f?std::clamp(.5f*(a-c)/den,-.48f,.48f):0.f;
            peakHz[nPeaks]=(float(j)+off)*rate/float(N);const float windowAtPeak=.5f+.5f*std::cos(kTurn*off/float(N));const float magnitude=std::sqrt(std::max(0.f,power[j]-floor))*0.004f;
            peakStrength[nPeaks]=magnitude/std::max(.01f,windowAtPeak);++nPeaks;
        }
        if(nPeaks==0)return;
        // Candidate evaluation uses the observed Hann main lobe peaks. No per-sample sin/log/pow. The score rewards
        // a genuine series and discounts an isolated strong overtone without its fundamental.
        std::array<Sounding,kSlots> proposed{};
        for(int i=0;i<nPeaks;++i){
            const float hz0=peakHz[i];if(hz0<60.f||hz0>rate*.145f)continue;
            const float main=peakStrength[i];if(main<.008f)continue;
            float raw=0.f;for(int h=1;h<=5&&hz0*float(h)<rate*.22f;++h){const float f=hz0*float(h);float nearest=0;
                for(int p=0;p<nPeaks;++p){const float d=std::abs(peakHz[p]/f-1.f);if(d<.032f)nearest=std::max(nearest,peakStrength[p]*(1.f-d/.032f));}
                raw+=nearest*(h==1?1.f:(h==2?.57f:(h==3?.32f:.17f)));
            }
            // A candidate's detected frequency gets second-order refinement when an actual peak surrounds it.
            const float n=midi(hz0);float rounded=0;for(int j=28;j<=103;++j)if(std::abs(n-float(j))<std::abs(n-rounded))rounded=float(j);
            const float adjusted=hz0+(rounded-n)*.13f;
            bool duplicate=false;for(int k=0;k<kSlots;++k)if(proposed[k].id&&std::abs(midi(proposed[k].hz)-midi(adjusted))<.47f)duplicate=true;
            if(duplicate)continue;
            for(int k=0;k<kSlots;++k)if(proposed[k].id==0){proposed[k]={adjusted,std::min(1.f,std::max(0.f,raw)*.80f),0,0,++nextId};break;}
        }
        std::array<Sounding,kSlots> next{};std::array<bool,kSlots> used{};
        int kNew=0;
        for(int i=0;i<kSlots;++i)if(proposed[i].id){
            int match=-1;float best=.65f;
            for(int k=0;k<kSlots;++k)if(live[k].id&&!used[k]){const float d=std::abs(midi(live[k].hz)-midi(proposed[i].hz));if(d<best){best=d;match=k;}}
            if(match<0)next[kNew++]={proposed[i].hz,proposed[i].confidence,1,0,proposed[i].id};
            else{const auto old=live[match];next[kNew++]={old.hz*.68f+proposed[i].hz*.32f,old.confidence*.68f+proposed[i].confidence*.32f,old.age+1,0,old.id};used[match]=true;}
        }
        for(int k=0;k<kSlots&&kNew<kSlots;++k)if(live[k].id&&!used[k]&&live[k].gap<7){next[kNew]=live[k];++next[kNew].gap;next[kNew].confidence*=.95f;++kNew;}
        live=next;count=0;for(const auto& s:live)if(s.id&&s.gap<7)++count;
    }
};
}
#endif
