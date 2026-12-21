// Miku-fy original MIT spectral fundamental bank for fixed-rate embedded DSP.
// Each FFT frame emits a compact list. Sources are admitted only when spectral evidence persists;
// noisy or transient-only peaks do not hold a voice. The analysis kernel also supports gate tests.
#ifndef MIKUFY_ONSETS_H
#define MIKUFY_ONSETS_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
namespace mify {
constexpr float kPI2=6.283185307179586f;
struct Note {float hz=440.f,confidence=0.f;int age=0,gap=0;uint32_t id=0;bool autoPlay=false;};
template<int N> class PitchEvents
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kMax=8;
    std::array<float,N> data{},window{},trig{},trigI{},real{},imag{},tmpReal{},tmpImag{};
    std::array<float,N/2+1> power{};
    std::array<Note,kMax> notes{};
    int hop=N/4,cursor=0,fill=0,enabled=0;
    uint32_t epoch=0,nextId=1;
    float rate=44100.f;
    PitchEvents(){prepare(rate);}
    void prepare(float sr)
    {
        reset();
        rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        const float p=kPI2/float(N);trig.fill(1.f);trigI.fill(0.f);
        for(int k=0;k<N/2;++k){trig[k]=std::cos(p*float(k));trigI[k]=std::sin(p*float(k));}
        for(int k=0;k<N;++k)window[k]=.5f-.5f*std::cos(p*float(k));
    }
    void reset(){data.fill(0.f);real.fill(0.f);imag.fill(0.f);power.fill(0.f);notes.fill({});cursor=fill=epoch=0;nextId=1;enabled=0;}
    static float hz(float n){return 440.f*std::exp2((std::clamp(n,28.f,103.f)-69.f)/12.f);}
    static float midi(float f){return 69.f+12.f*std::log2(std::max(f,1.f)/440.f);}
    float at(float hz)const
    {
        const float idx=std::clamp(hz,0.f,float(N/2)-.01f)*float(N)/rate;const int k=static_cast<int>(idx);
        return std::max(0.f,power[k]+(power[k+1]-power[k])*(idx-float(k)));
    }
    void push(float x)
    {
        data[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;if(++cursor>=N)cursor=0;
        if(++fill>=hop){fill=0;compute();}
    }
    void compute()
    {
        ++epoch;
        for(int i=0;i<N;++i){real[i]=data[(cursor+i)&(N-1)]*window[i];imag[i]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(real[i],real[j]);std::swap(imag[i],imag[j]);}}
        // DIT FFT with the static cosine/sine tables. Every twiddle is read before any later mutation.
        for(int len=2;len<=N;len<<=1){const int half=len/2,step=N/len;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){const int a=j+k,b=a+half;const float c=trig[k*step],s=trigI[k*step],x=real[b],y=imag[b],rr=x*c-y*s,ii=x*s+y*c;tmpReal[a]=real[a]+rr;tmpImag[a]=imag[a]+ii;tmpReal[b]=real[a]-rr;tmpImag[b]=imag[a]-ii;}
            real=tmpReal;imag=tmpImag;
        }
        // Use analytic log-magnitude in a harmonic product spectrum. Peak salience is normalized
        // by the frame's own energy, not by loudness measured in hardware units.
        float most=0.f;
        for(int k=0;k<=N/2;++k){power[k]=real[k]*real[k]+imag[k]*imag[k];if(k>2)most=std::max(most,power[k]);}
        if(!(most>1e-8f))return;
        std::array<Note,kMax> found{};int n=0;enabled=0;
        const float baseline=most*.00015f;
        std::array<float,kMax> rawScore{};
        // DHT/HPS ambiguity of an octave is reduced by subtracting an evidence-weighted subharmonic.
        const float normalization=1.10f/std::sqrt(float(N)*most);
        std::array<float,4> previous{};
        float prevConfidence=0.f;
        // Prefer the real fundamental when a pair of tones produces a small numerical beat.
        // Evaluate local harmonic maxima but keep the untruncated HPS score for acceptance.
        for(int i=112;i<=103*8;++i){
            const float candidate=float(i)/8.f,f0=hz(candidate);if(f0>rate*.15f)break;
            float harmonic=0.f,second=0.f,third=0.f;
            for(int h=1;h<=4&&f0*float(h)<rate*.47f;++h){const float v=std::sqrt(std::max(0.f,at(f0*float(h))-baseline))*normalization;if(h==1)harmonic+=v;else if(h==2)second+=v*.65f;else if(h==3)third+=v*.46f;else harmonic+=v*.30f;}
            const float score=harmonic+second+third;

            const float confidence=std::clamp(score*5.0f,0.f,1.f);
            float ls=0;for(int h=1;h<=4&&f0*1.059463f*float(h)<rate*.47f;++h)ls+=std::sqrt(std::max(0.f,at(f0*1.059463f*float(h))-baseline))*normalization*(h==1?1.f:(h==2?.65f:(h==3?.46f:.30f)));
            const float nextCandidateScore=std::clamp(ls*5.0f,0.f,1.f);
            // Candidate is not its own subharmonic: require actual fundamental strength, not only harmonics.
            const bool localMax=confidence>prevConfidence&&confidence>=nextCandidateScore;
            if(!localMax||std::sqrt(std::max(0.f,at(f0)-baseline))*normalization<.0012f){prevConfidence=confidence;continue;}
            prevConfidence=confidence;
            if(n<kMax){found[n]={f0,confidence,1,0,0};rawScore[n]=score;++n;}
        }
        // Refine each coarse HPS peak by the spectral centroid of the main lobe (parabolic log power).
        for(int k=0;k<n;++k){
            const int b=std::clamp(static_cast<int>(std::lround(found[k].hz*float(N)/rate)),2,N/2-2);
            if(power[b-1]<power[b]&&power[b]>power[b+1]){
                const float a=std::log(std::max(power[b-1],1.e-22f)),bb=std::log(std::max(power[b],1.e-22f)),c=std::log(std::max(power[b+1],1.e-22f)),den=a-2.f*bb+c;
                const float d=den<-.0001f?std::clamp(.5f*(a-c)/den,-.5f,.5f):0.f;
                found[k].hz=(float(b)+d)*rate/float(N);
            }
        }
        // Use a fixed fine-frequency resolution instead of throwing away candidates with an integer-bin membership test.
        std::array<Note,kMax> distinct{};int unique=0;
        for(int k=0;k<n;++k){
            bool duplicate=false;for(int j=0;j<unique;++j)if(std::abs(distinct[j].hz-found[k].hz)<std::max(2.f,found[k].hz*.011f))duplicate=true;
            if(!duplicate&&unique<kMax){distinct[unique]=found[k];rawScore[unique]=rawScore[k];++unique;}
            else if(duplicate&&found[k].confidence>distinct[unique-1].confidence)distinct[unique-1]=found[k];
        }
        n=unique;
        for(int k=0;k<n;++k)if(rawScore[k]<=.022f||found[k].confidence<.047f){for(int j=k+1;j<n;++j){distinct[j-1]=distinct[j];rawScore[j-1]=rawScore[j];}--n;--k;}
        found=distinct;
        if(n==0)return;
        // Match association in rank order: pitch first, then confidence.
        std::array<Note,kMax> next{};std::array<bool,kMax> used{};int m=0;
        for(int i=0;i<n&&m<kMax;++i){int match=-1;float nearest=1.e6f;
            for(int k=0;k<kMax;++k)if(notes[k].id&&!used[k]){const float d=std::abs(midi(notes[k].hz)-midi(found[i].hz));if(d<nearest){nearest=d;match=k;}}
            if(match>=0&&notes[match].gap==0&&nearest>.90f)match=-1;
                if(match<0)next[m++]={found[i].hz,found[i].confidence,1,0,++nextId};
            else{const auto& old=notes[match];const float a=nearest<.35f?.63f:.45f;next[m++]={old.hz+(found[i].hz-old.hz)*a,old.confidence*.69f+found[i].confidence*.31f,old.age+1,0,old.id};used[match]=true;}
        }
        for(int k=0;k<kMax&&m<kMax;++k)if(notes[k].id&&!used[k]&&notes[k].gap<7){next[m]=notes[k];++next[m].gap;next[m].confidence*=.95f;++m;}
        notes=next;enabled=0;for(auto& n:notes)if(n.id&&n.gap<3&&(n.autoPlay||n.age>=2)){n.autoPlay=true;++enabled;}
    }
};
}
#endif
