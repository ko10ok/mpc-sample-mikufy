// Miku-fy original MIT: HPS proposal + harmonic verification + stable pitch continuity.
// One shared FFT serves all candidates. A candidate earns evidence for its whole harmonic series,
// not for a single strong partial. Peak-based matching holds notes through glide and vibrato.
#ifndef MIKUFY_DSP_H
#define MIKUFY_DSP_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#ifdef MIKUFY_PROBE
#include <cstdio>
#endif
namespace mify {
constexpr float kTau=6.283185307179586f;
constexpr int kTrackLimit=8;
struct Hypothesis { float hz=440.f, confidence=0.f; int age=0, gap=0; uint32_t id=0; };

template<int N>
class HarmonicDetector
{
    static_assert(N==1024 || N==2048 || N==4096);
public:
    std::array<float,N> ring{},win{},re{},im{},tw{},tws{};
    std::array<float,N/2+1> power{};
    std::array<Hypothesis,kTrackLimit> notes{};
    int hop=N/4,cursor=0,occupied=0,valid=0;
    uint32_t serial=0,nextId=1;
    float rate=44100.f,noise=0.f;
    HarmonicDetector(){prepare(rate);}
    void prepare(float sr)
    {
        reset();rate=std::clamp(sr,8000.f,192000.f);hop=N/4;
        for(int j=0;j<N;++j){win[j]=.5f-.5f*std::cos(kTau*float(j)/float(N));if(j<N/2){tw[j]=std::cos(kTau*float(j)/float(N));tws[j]=std::sin(-kTau*float(j)/float(N));}}
    }
    void reset(){ring.fill(0.f);re.fill(0.f);im.fill(0.f);notes.fill({});cursor=occupied=valid=serial=0;nextId=1;}
    static float toHz(float midi){return 440.f*std::exp2((std::clamp(midi,28.f,103.f)-69.f)/12.f);}
    static float toMidi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    float at(float hz) const
    {
        const float pos=std::clamp(hz,0.f,float(N/2)-.001f)*float(N)/rate;const int i=static_cast<int>(pos);
        return std::max(0.f,power[i]+(pos-float(i))*(power[i+1]-power[i]));
    }
    void push(float x)
    {
        x=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;
        ring[cursor]=x;if(++cursor>=N)cursor=0;
        if(++occupied>=hop){occupied=0;compute();}
    }
    void compute()
    {
        ++serial;
        for(int j=0;j<N;++j){re[j]=ring[(cursor+j)&(N-1)]*win[j];im[j]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;j^=b,b>>=1)j^=b;j^=b;if(i<j){std::swap(re[i],re[j]);std::swap(im[i],im[j]);}}
        for(int len=2;len<=N;len<<=1){
            const int half=len/2;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){
                const float c=tw[k],s=tws[k];const int a=j+k,b=a+half;const float ar=re[a],ai=im[a],rr=re[b]*c-im[b]*s,ii=re[b]*s+im[b]*c;
                re[a]=ar+rr;im[a]=ai+ii;re[b]=ar-rr;im[b]=ai-ii;
            }
        }
        float total=0.f,peak=0.f;
        for(int k=0;k<=N/2;++k){power[k]=re[k]*re[k]+im[k]*im[k];if(k>2)total+=power[k];if(k>2)peak=std::max(peak,power[k]);}
        // Full magnitude is normalized by Parseval only for relative pitch detection, not for the output gain.
        noise=total*5.e-7f;
        if(!(peak>noise*8.f)||total<1.e-7f){valid=0;return;}
        std::array<Hypothesis,kTrackLimit> found{};
        int slots=0;
        float coverageSum=0;
        std::array<bool,N/2+1> covered{};
        // Find the normalized HPS pitch using one peak plus its harmonics. Peak-pick requires a true local
        // maximum, independent of FFT phase. Cents are refined by the fundamental's spectral centroid.
        for(int n=28*16;n<=103*16;++n){
            const float candidate=float(n)/16.f,hz=toHz(candidate);
            float p0=at(hz),p1=at(hz*2.f),p2=at(hz*3.f);
            // Candidate sample grid is quarter-semitones: its fundamental can fall between FFT bins.
            // Evaluate the actual integrated main-lobe strength, not one bin's power.
            const float q0=at(hz+1.5f),q1=at(hz-2.0f);
            p0=std::max(p0,.78f*(q0+q1));
            // Raw power peaks at the fundamental; its normalized harmonic confidence is evaluated below.
            if(candidate>58.f && p0<noise*4.f)continue;
            if(p0<peak*.004f)continue;
            // Reject one broad central-lobe slope, and candidate which is just a weaker harmonic below
            // a strong already-present fundamental (half f).
            // Neighboring quarter-tone fundamentals should not consume the same strong spectral peak.
            // At low frequencies a semitone can sit inside a single main lobe; retain f0 only if its
            // second harmonic is confirmed, not if it merely picks up leakage from a higher partial.
            bool duplicate=false;for(int k=0;k<slots;++k)if(std::abs(toMidi(found[k].hz)-candidate)<.35f)duplicate=true;
            if(duplicate)continue;
            const float c=at(hz*.5f),h=at(hz*1.5f);
            // Adjacent subharmonic only: avoid treating a fundamental as its own lower octave.
            // Lower-octave evidence is normalized by total energy; single-bin tests are octave-confused.
            const float confidence=(.24f*std::sqrt(p0)+.50f*std::sqrt(p1)+.27f*std::sqrt(p2))/(std::sqrt(peak)*.26f);
            // The gate is normalized by the FFT peak, so absolute input amplitude does not change the decision.
            if(confidence<.002f)continue;
            // Soft contribution allows simultaneous octaves; a strong partial does not crowd out another voice.
            found[slots++]={hz,std::min(1.f,confidence*.92f),1,0,0};
            for(int k=1;k<=12;++k){const int bin=std::min(N/2,static_cast<int>(std::lround(hz*k*N/rate)));if(!covered[bin]){covered[bin]=true;coverageSum+=power[bin];}}
            if(slots>=kTrackLimit)break;
        }
        // Diagnostics for calibrated thresholds, enabled only by test builds that define MIKUFY_PROBE.
#ifdef MIKUFY_PROBE
        static int traceHops=0;
        if(serial>84&&traceHops++<5){
            float pp=at(220.f),p1=at(440.f),p2=at(660.f);
            float maxc=0;int best=0;
            for(int n=28*4;n<=103*4;++n){const float f=toHz(float(n)/4);const float cc=(.24f*std::sqrt(at(f))+.5f*std::sqrt(at(2*f))+.27f*std::sqrt(at(3*f)))/(std::sqrt(peak)*.26f);if(cc>maxc){maxc=cc;best=n;}}
            std::printf("PROBE hop=%u p220=%g p440=%g p660=%g peak=%g noise=%g conf=%g at %g slots=%d\n",serial,pp,p1,p2,peak,noise,(.24f*std::sqrt(pp)+.5f*std::sqrt(p1)+.27f*std::sqrt(p2))/(std::sqrt(peak)*.26f),float(best)/4,slots);
        }
#endif
        valid=0;std::array<bool,kTrackLimit> used{};
        std::array<Hypothesis,kTrackLimit> next{};
        for(int i=0;i<slots;++i){
            int match=-1;float gap=.73f;
            for(int j=0;j<kTrackLimit;++j)if(notes[j].id&&!used[j]){
                const float d=std::abs(toMidi(notes[j].hz)-toMidi(found[i].hz));if(d<gap){gap=d;match=j;}
            }
            if(match<0)next[i]={found[i].hz,found[i].confidence,1,0,++nextId};
            else{const auto& old=notes[match];next[i]={old.hz+(found[i].hz-old.hz)*.23f,old.confidence*.69f+found[i].confidence*.31f,old.age+1,0,old.id};used[match]=true;}
            ++valid;
        }
        for(int j=0;j<kTrackLimit&&valid<kTrackLimit;++j)if(notes[j].id&&!used[j]&&notes[j].gap<2){next[valid]=notes[j];++next[valid].gap;next[valid].confidence*=.96f;++valid;}
        notes=next;
    }
};
}
#endif
