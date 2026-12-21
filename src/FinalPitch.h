// Miku-fy original MIT: offline-calibrated harmonic peak attribution, streaming edition.
// Candidate generation and verification are separate: HPS creates a shortlist; a single source
// assignment identifies its actual harmonics. The shared spectral memory avoids per-note FFTs.
#ifndef MIKUFY_FINAL_PITCH_H
#define MIKUFY_FINAL_PITCH_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace mf {
constexpr float kPi2=6.283185307179586f;
struct ObservedPeak {float hz=440.f,magnitude=0.f;};
struct Result {float hz=440.f,confidence=0.f;int hits=0,miss=0;uint32_t id=0;};
template<int N> class PitchEstimate
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kMax=8,kPeak=20;
    std::array<float,N> sample{},cos{},sin{},re{},im{},pow{},a_re{},a_im{};
    std::array<float,N> tw{};
    ~PitchEstimate()=default;
    std::array<ObservedPeak,kPeak> peaks{};
    std::array<Result,kMax> active{};
    int peakCount=0,cursor=0,unusedSamples=0,hop=N/4,count=0;
    uint32_t serial=0,nextId=1;
    float rate=44100.f,largest_=0.f,maxRate=44100.f;
    int windowMode=0,sizeHint=N;
    std::array<float,3> windowLengths{0.023f,0.046f,0.093f};
    PitchEstimate(){prepare(rate);}
    void reset(){sample.fill(0.f);re.fill(0.f);im.fill(0.f);pow.fill(0.f);active.fill({});cursor=unusedSamples=peakCount=serial=count=0;nextId=1;}
    void prepare(float sr)
    {
        reset();rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int k=0;k<N/2;++k){const float phi=kPi2*float(k)/float(N);cos[k]=std::cos(phi);sin[k]=std::sin(-phi);}
    }
    static float toHz(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
    float peek()const{return largest_;}
    static float toNote(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    float value(float hz)const
    {
        const float x=std::clamp(hz,0.f,float(N/2)-.004f)*float(N)/rate;const int k=static_cast<int>(x);
        return pow[k]+(pow[k+1]-pow[k])*(x-float(k));
    }
    void input(float x)
    {
        sample[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;if(++cursor>=N)cursor=0;
        if(++unusedSamples>=hop){unusedSamples=0;analyze();}
    }
    void analyze()
    {
        ++serial;peakCount=0;
        for(int j=0;j<N;++j){re[j]=sample[(cursor+j)&(N-1)]*(.5f-.5f*std::cos(kPi2*float(j)/float(N)));im[j]=0.f;}
        // Radix-2 normalized DFT. Decimation in frequency consumes only the butterfly values computed
        // in this iteration; the input and scratch buffers are explicitly distinct.
        for(int len=N;len>=2;len>>=1){
            const int half=len/2,step=N/len;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){
                const int a=j+k,b=a+half;const float c=cos[k*step],s=sin[k*step];
                const float inR=re[a],inI=im[a],oddR=re[b],oddI=im[b];
                a_re[a]=inR+oddR;a_im[a]=inI+oddI;
                a_re[b]=(inR-oddR)*c-(inI-oddI)*s;a_im[b]=(inR-oddR)*s+(inI-oddI)*c;
            }
            re.swap(a_re);im.swap(a_im);
        }
        // Reorder into canonical bins because pitch ratios depend on frequency index, not bit-reversed slots.
        a_re.fill(0.f);a_im.fill(0.f);
        constexpr int pitchBits=N==1024?10:(N==2048?11:12);
        for(unsigned g=0;g<N;++g){unsigned rev=0;for(int j=0;j<pitchBits;++j)rev=rev<<1|((g>>j)&1u);a_re[rev]=re[g];a_im[rev]=im[g];}
        float total=0.f, largest=0.f;
        // For spectral proportions use amplitude squared relative to signal energy, including window gain.
        for(int k=0;k<=N/2;++k){const float x=a_re[k],y=a_im[k];pow[k]=x*x+y*y;if(k>2){total+=pow[k];largest=std::max(largest,pow[k]);}}
        const float energy=total/(float(N)*float(N)*.375f);
        largest_=largest;
        // Store only normalized Fourier coefficients; a multiplicative signal gain cancels from candidate ratios.
        if(largest<1.e-8f||total<1.e-7f)return;
        for(int k=2;k<N/2-3&&peakCount<kPeak;++k){
            if(pow[k]<=pow[k-1]||pow[k]<=pow[k+1]||pow[k]<largest*.00016f)continue;
            const float a=std::log(std::max(pow[k-1],1.e-20f)),b=std::log(std::max(pow[k],1.e-20f)),c=std::log(std::max(pow[k+1],1.e-20f)),den=a-2.f*b+c;
            const float off=den<-.00006f?std::clamp(.5f*(a-c)/den,-.48f,.48f):0.f;
            // Calibrate magnitude independent of N: raw energy first, normalized power second.
            peaks[peakCount++]={(float(k)+off)*rate/float(N),std::sqrt(std::max(0.f,pow[k]-largest*.00016f)/total)};
            (void)energy;
        }
        // HPS candidates over the observed peak set, not a rigid chromatic annotation.
        std::array<Result,kMax> proposed{};
        std::array<bool,kPeak> consumed{};
        int n=0;
        for(int turn=0;turn<kMax&&turn<peakCount;++turn){
            float bestScore=0.f,bestHz=0.f;int chosen=0;
            for(int j=0;j<peakCount;++j){
                if(consumed[j])continue;
                const float h=peaks[j].hz;if(h<60.f||h>rate*.165f)continue;
                bool duplicate=false;for(int k=0;k<n;++k)if(std::abs(toNote(h/proposed[k].hz))<.42f)duplicate=true;
                if(duplicate)continue;
                // Harmonics must borrow from the candidate's own fundamental support. A single loud
                // line with tiny sidebands at multiples should not be promoted to an extra voice.
                float score=0.f;
                for(int m=1;m<=4;++m){const float f=m*h;if(f>rate*.23f)break;
                    float p=0.f;for(int q=0;q<peakCount;++q)if(!consumed[q]){const float delta=std::abs(peaks[q].hz/f-1.f);if(delta<.023f)p+=peaks[q].magnitude*std::sqrt(std::max(0.f,1.f-delta/.023f));}
                    score+=p*std::pow(float(m),-.7f);
                }
                score*=std::sqrt(peaks[j].magnitude)*3.f;
                // Every sustained overtone is still allowed its own candidate when it has real energy.
                if(score>bestScore&&peaks[j].magnitude>.040f){bestScore=score;bestHz=h;chosen=j;}
            }
            if(bestScore<.045f)break;
            proposed[n++]={bestHz,std::min(1.f,bestScore*.49f),1,0,0};consumed[chosen]=true;
        }
        // Match each proposal to at most one sustained track; unconfirmed matches remain tentative.
        std::array<bool,kMax> used{};std::array<Result,kMax> target{};int m=0;
        for(int i=0;i<n;++i){
            int match=-1;float closest=.72f;
            for(int k=0;k<kMax;++k)if(active[k].id&&!used[k]){const float d=std::abs(toNote(active[k].hz)-toNote(proposed[i].hz));if(d<closest){closest=d;match=k;}}
            if(match<0)target[m++]={proposed[i].hz,proposed[i].confidence,1,0,++nextId};
            else{const auto& old=active[match];target[m++]={old.hz*.71f+proposed[i].hz*.29f,old.confidence*.68f+proposed[i].confidence*.32f,old.hits+1,0,old.id};used[match]=true;}
        }
        for(int i=0;i<kMax&&m<kMax;++i)if(active[i].id&&!used[i]&&active[i].miss<2){target[m]=active[i];++target[m].miss;target[m].confidence*=.95f;++m;}
        active=target;count=0;for(const auto& t:active)if(t.id&&t.hits>=2&&t.miss<2)++count;
    }
    void imagStep(float& a,float oldI,float rr) {a=oldI+rr;}
};
}
#endif
