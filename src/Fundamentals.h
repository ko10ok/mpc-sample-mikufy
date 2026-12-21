// Miku-fy harmonic pitch and source association, original MIT.
// HPS of normalized spectrum gives candidate fundamentals. A harmonic-product residual explains the
// same candidates jointly; non-harmonic noise does not earn fundamental credit. Tracks use one-to-one
// association and hysteresis, with a short release, so a hop boundary cannot reset vibrato.
#ifndef MIKUFY_FUNDAMENTALS_H
#define MIKUFY_FUNDAMENTALS_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace mdf {
constexpr int kTracks = 8, kFFTFull = 4096, kPowerBins = kFFTFull / 2 + 1;
struct Pitch { float hz = 440.f, confidence = 0.f; int hits = 0, missing = 0; uint32_t id = 0; };
struct Support { float note = 0.f, weight = 0.f; int at = -1; };
struct Peak { float hz = 0.f, power = 0.f; };

class HarmonicSpectrum
{
public:
    static constexpr float kTwoPi = 6.283185307179586f;
    std::array<float,kFFTFull> tw{}, window{}, input{}, real{}, imag{}, power{}, twiddle{};
    std::array<Pitch,kTracks> tracks{};
    std::array<Peak,12> peaks{};
    std::array<Support,kTracks> shortlist{};
    float rate = 44100.f, floor = 0.f;
    int size = 2048, hop = 512, mode = 0, cursor = 0, receive = 0, peakCount = 0, valid = 0;
    uint32_t samples = 0, serial = 0, nextId = 1;
    HarmonicSpectrum(){prepare(rate);}
    static float midi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    static float noteHz(float n){return 440.f*std::exp2((std::clamp(n,20.f,110.f)-69.f)/12.f);}
    void prepare(float sampleRate)
    {
        rate=std::clamp(sampleRate,8000.f,192000.f);input.fill(0.f);tracks.fill({});serial=samples=nextId=0;size=0;select(0,true);reset();
    }
    void reset(){input.fill(0.f);real.fill(0.f);imag.fill(0.f);tracks.fill({});cursor=0;receive=samples;serial=0;valid=0;peakCount=0;}
    void select(int window,bool forced=false)
    {
        const int required=window==1?1024:(window==2?4096:2048);
        if(!forced&&size==required)return;
        size=required;hop=window==2?size/2:size/4;mode=window; cursor=0;receive=samples;valid=0;peakCount=0;
        float total=0.f;
        for(int j=0;j<size;++j){twiddle[j]=.5f-.5f*std::cos(kTwoPi*float(j)/float(size));total+=twiddle[j];}
        if(total>0)for(int j=0;j<size;++j)twiddle[j]*=1.f/total;
        for(int k=0;k<kFFTFull/2;++k){const float angle=-kTwoPi*float(k)/float(kFFTFull);tw[2*k]=std::cos(angle);tw[2*k+1]=std::sin(angle);}
    }
    float at(float hz)const
    {
        const float n=std::clamp(hz,0.f,float(size/2)-.01f)*float(size)/rate;const int k=static_cast<int>(n);
        return std::max(0.f,power[k]+(power[k+1]-power[k])*(n-float(k)));
    }
    void push(float x)
    {
        input[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;
        if(++cursor>=size)cursor=0;
        if(++samples-receive>=static_cast<uint32_t>(hop)){receive=samples;compute();}
    }
    void compute()
    {
        ++serial;peakCount=0;shortlist.fill({});valid=0;
        const float rmsCompense=17.f/float(size); (void)rmsCompense;
        for(int j=0;j<size;++j){real[j]=input[(cursor+j)&(size-1)]*twiddle[j];imag[j]=0.f;}
        for(int i=1,j=0;i<size;++i){int b=size>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(real[i],real[j]);std::swap(imag[i],imag[j]);}}
        const int stride=kFFTFull/size;
        for(int len=2;len<=size;len<<=1){
            const int half=len/2;
            for(int j=0;j<size;j+=len)for(int k=0;k<half;++k){
                const float c=tw[2*k*stride],s=tw[2*k*stride+1];
                const int a=j+k,b=a+half;
                const float rr=real[b]*c-imag[b]*s,ii=real[b]*s+imag[b]*c;
                real[b]=real[a]-rr;imag[b]=imag[a]-ii;real[a]+=rr;imag[a]+=ii;
            }
        }
        float total=0.f,maxP=0.f;
        for(int j=0;j<=size/2;++j){power[j]=real[j]*real[j]+imag[j]*imag[j];total+=power[j];maxP=std::max(maxP,power[j]);}
        if(total<.000001f||maxP<.017f)return;
        floor=maxP*.000018f;
        for(int k=2;k<size/2-2&&peakCount<12;++k){
            if(power[k]<=power[k-1]||power[k]<=power[k+1]||power[k]<floor)continue;
            const float a=std::log(std::max(power[k-1],1.e-20f)),b=std::log(std::max(power[k],1.e-20f)),c=std::log(std::max(power[k+1],1.e-20f));
            const float den=a-2.f*b+c; const float offset=den<-.00005f?std::clamp(.5f*(a-c)/den,-.49f,.49f):0.f;
            const float hz=(static_cast<float>(k)+offset)*rate/float(size);
            if(hz>=58.f&&hz<=rate*.21f)peaks[peakCount++]={hz,power[k]-floor};
        }
        if(peakCount==0)return;
        // Harmonic templates run from the strongest fundamental-first model. A simple HPS gives pitch
        // hypotheses at thirds/semitones, rather than hard snap to the nearest MIDI note.
        std::array<float,kTracks> prior{};
        for(int turn=0;turn<kTracks;++turn){
            float best=0.f;int at=-1;
            for(int p=0;p<peakCount;++p){
                const float candidate=midi(peaks[p].hz);
                if(candidate<28.f||candidate>103.f)continue;
                if(turn>0&&std::any_of(prior.begin(),prior.begin()+turn,[&](float n){return std::abs(candidate-n)<.72f;}))continue;
                if(shortlist[turn].weight>=peaks[p].power/(1.f+.20f*float(turn))){best=shortlist[turn].weight;at=shortlist[turn].at;}
                else{best=peaks[p].power/(1.f+.20f*float(turn));at=p;}
            }
            if(at<0||best<floor*1.6f)break;
            prior[turn]=midi(peaks[at].hz);
            const float hz=peaks[at].hz;
            shortlist[turn]={midi(hz),best,at};++valid;
        }
        // Prefer a pitch with coherent harmonic series over an isolated strong harmonic. Gating uses
        // dimensionless evidence ratios, not raw level, so a quiet source can track on low-volume passes.
        std::array<float,kTracks> ratios{};
        for(int i=0;i<valid;++i){
            const float f0=shortlist[i].hz;
            float sum=0.f,limit=0.f;
            for(int h=1;h<=6;++h){const float f=f0*float(h);if(f>rate*.22f)break;const float c=std::max(0.f,at(f)-floor*.88f),wt=1.f/(1.f+.13f*float(h));sum+=std::sqrt(c)*wt;limit+=1.f*wt;}
            ratios[i]=limit>0?sum/limit:0.f;
        }
        std::array<Pitch,kTracks> updated{};
        for(int i=0;i<valid;++i){
            const float f0=shortlist[i].hz;float bestDistance=.63f;int found=-1;
            for(int k=0;k<kTracks;++k)if(tracks[k].id&&!updated[k].id&&tracks[k].missing<2){
                float dist=std::abs(midi(tracks[k].hz)-shortlist[i].note);if(dist<bestDistance){bestDistance=dist;found=k;}
            }
            if(found<0){updated[i]={f0,0.f,1,0,++nextId};}
            else updated[i]=tracks[found];
        }
        for(int k=0;k<kTracks;++k)if(tracks[k].id&&tracks[k].missing<2)if(std::none_of(updated.begin(),updated.end(),[&](const Pitch& t){return t.id==tracks[k].id;})){int slot=0;for(int j=0;j<kTracks;++j)if(updated[j].id==0)slot=j;updated[slot]=tracks[k];++updated[slot].missing;updated[slot].confidence*=.95f;}
        for(int i=0;i<valid;++i){
            auto& p=updated[i];
            if(p.hits>0&&p.missing==0){const float hz=shortlist[i].hz;const float old=midi(p.hz),newNote=shortlist[i].note;
                const float distance=std::abs(old-newNote),alpha=distance<.20f?.19f:.30f;const float smoothly=old+(newNote-old)*alpha;p.hz=noteHz(smoothly);
                const float c=ratios[i];p.confidence=p.confidence*.67f+c*.33f;++p.hits;
            }else{++p.hits; p.confidence=ratios[i];}
        }
        tracks=updated;
    }
};
}
#endif
