// Miku-fy original MIT: stable harmonic peak association, no per-voice FFT or voice stealing by tentative noise.
// Model: observed local peaks in the mixed signal; an octave relationship is resolved by the lowest active strong peak.
#ifndef MIKUFY_SELECTOR_H
#define MIKUFY_SELECTOR_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace mfy {
constexpr float kCircle=6.283185307179586f;
inline float Hz(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
inline float Note(float hz){return 69.f+12.f*std::log2(std::max(1.f,hz)/440.f);}
struct Source {float hz=440.f,confidence=0.f;int age=0,miss=0;uint16_t id=0;};
template<int N> class HarmonicSelector
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kSources=4,kPeaks=12;
    static constexpr int kLog=1024;
    std::array<float,N> input{},window{},cos{},sin{},real{},imag{},re2{},im2{},power{};
    std::array<float,kPeaks> peakHz{},peakMagnitude{};
    std::array<Source,kSources> active{};
    std::array<Source,kSources> pending{};
    int count=0,peakCount=0,cursor=0,ready=0,hop=N/4;
    uint16_t nextId=1;
    uint32_t frame=0;
    float rate=44100.f;
    HarmonicSelector(){prepare(rate);}
    void reset(){input.fill(0.f);real.fill(0.f);imag.fill(0.f);power.fill(0.f);active.fill({});pending.fill({});cursor=ready=frame=count=peakCount=0;nextId=1;}
    void prepare(float sr)
    {
        reset();rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int i=0;i<N/2;++i){cos[i]=std::cos(kCircle*float(i)/float(N));sin[i]=std::sin(kCircle*float(i)/float(N));}
        for(int i=0;i<N;++i)window[i]=.5f-.5f*std::cos(kCircle*float(i)/float(N));
    }
    float at(float hz)const
    {
        const float position=std::clamp(hz,0.f,float(N/2)-.01f)*float(N)/rate;const int i=static_cast<int>(position);
        return std::max(0.f,power[i]+(power[i+1]-power[i])*(position-float(i)));
    }
    void push(float x)
    {
        input[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;if(++cursor>=N)cursor=0;
        if(++ready>=hop){ready=0;analyze();}
    }
    void analyze()
    {
        ++frame;peakCount=0;
        for(int i=0;i<N;++i){real[i]=input[(cursor+i)&(N-1)]*window[i];imag[i]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(real[i],real[j]);std::swap(imag[i],imag[j]);}}
        for(int len=2;len<=N;len<<=1){
            const int half=len/2,step=N/len;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){
                const int a=j+k,b=a+half;const float r=real[b]*cos[k*step]-imag[b]*sin[k*step],i0=real[b]*sin[k*step]+imag[b]*cos[k*step];
                re2[a]=real[a]+r;im2[a]=imag[a]+i0;re2[b]=real[a]-r;im2[b]=imag[a]-i0;
            }
            real=re2;imag=im2;
        }
        float peak=0.f;
        for(int j=0;j<=N/2;++j){power[j]=real[j]*real[j]+imag[j]*imag[j];peak=std::max(peak,power[j]);}
        if(!(peak>1.e-8f)||!std::isfinite(peak))return;
        // Keep measured peak frequency, refine its lobe with log magnitude parabola, not MIDI quantization.
        const float floor=peak*.00014f;
        for(int j=5;j<N/2-4&&peakCount<kPeaks;++j){
            if(power[j]<=power[j-1]||power[j]<=power[j+1]||power[j]<floor)continue;
            const float a=std::log(std::max(power[j-1],1.e-22f)),b=std::log(std::max(power[j],1.e-22f)),c=std::log(std::max(power[j+1],1.e-22f)),den=a-2.f*b+c;
            if(den>-.0001f)continue;
            const float off=std::clamp(.5f*(a-c)/den,-.49f,.49f);
            const float hz=(float(j)+off)*rate/float(N);
            if(hz<55.f||hz>std::min(8000.f,rate*.18f))continue;
            // Hann-window main lobe has fallback at fractional bin distance; remove leakage before measuring harmonics.
            const float lobe=.5f+.5f*std::cos(kCircle*off/float(N));
            const float mag=std::sqrt(std::max(0.f,power[j]-floor))/std::sqrt(float(N))/.5f/std::max(.01f,lobe);
            bool duplicate=false;for(int k=0;k<peakCount;++k)if(std::abs(Note(peakHz[k])-Note(hz))<.58f)duplicate=true;
            if(duplicate)continue;
            peakHz[peakCount]=hz;peakMagnitude[peakCount]=mag;++peakCount;
        }
        std::array<Source,kSources> proposed{};int proposedCount=0;
        for(int i=0;i<peakCount;++i){
            const float hz=peakHz[i],scale=peakMagnitude[i];
            if(scale<.004f)continue;
            // Harmonic support normalized by main lobe amplitude, not by total level. Rewards coherent harmonics.
            float score=0.f;for(int h=1;h<=6;++h){const float mul=hz*float(h);if(mul>rate*.22f)break;score+=std::sqrt(at(mul))/scale*(h==1?1.f:1.f/std::sqrt(float(h)));}
            const float confidence=std::clamp(score*.22f-1.98f,0.f,1.f);
            if(confidence<.09f)continue;
            bool duplicate=false;for(int p=0;p<proposedCount;++p)if(std::abs(Note(proposed[p].hz)-Note(hz))<.57f)duplicate=true;
            if(duplicate||proposedCount>=kSources)continue;
            proposed[proposedCount++]={hz,confidence,1,0,0};
        }
        std::array<bool,kSources> used{};int matched=0;
        std::array<Source,kSources> current{};
        for(int i=0;i<proposedCount;++i){
            int match=-1;float dMin=.67f;
            for(int k=0;k<kSources;++k)if(active[k].id&&!used[k]&&active[k].age>0){const float d=std::abs(Note(proposed[i].hz)-Note(active[k].hz));if(d<dMin){dMin=d;match=k;}}
            if(match<0){pending[matched++]={proposed[i].hz,proposed[i].confidence,1,0,0};}
            else{const auto& old=active[match];current[matched++]={old.hz+(proposed[i].hz-old.hz)*.43f,old.confidence*.41f+proposed[i].confidence*.59f,old.age+1,0,old.id};used[match]=true;}
        }
        for(int k=0;k<kSources&&matched<kSources;++k)if(active[k].id&&!used[k]){current[matched]=active[k];++current[matched].miss;current[matched].confidence*=.87f;++matched;}
        // A newly proposed sound is tentative until observed again in the same narrow pitch neighborhood.
        for(int i=0;i<matched;++i)if(current[i].id==0){
            for(int k=0;k<kSources;++k)if(pending[k].id==0&&pending[k].age>0&&std::abs(Note(pending[k].hz)-Note(current[i].hz))<.65f){
                current[i].id=nextId++;pending[k].age=0;break;
            }
        }
        active=current;for(int k=0;k<kSources;++k)if(active[k].age==1){pending[k].hz=active[k].hz;pending[k].age=1;}
        for(int k=0;k<kSources;++k)if(pending[k].age>0){
            bool seen=false;for(const auto& s:active)if(s.age==1&&s.id&&std::abs(Note(s.hz)-Note(pending[k].hz))<.65f)seen=true;
            if(!seen)pending[k].age=0;
        }
        count=0;for(const auto& s:active)if(s.id&&s.age>1&&s.miss<5)++count;
    }
};
}
#endif
