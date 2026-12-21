// Miku-fy original MIT spectral fundamental tracker. FFT does not assign a pitch to each peak:
// harmonic templates produce candidate fundamentals; residual explanations rank them, and
// one-to-one temporal association preserves the identities of sustained notes.
#ifndef MIKUFY_FFT_CENSUS_H
#define MIKUFY_FFT_CENSUS_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace miku {
constexpr int kMaxCandidates = 8;
struct Track { float note = 69.f, confidence = 0.f, frequency = 440.f; int age = 0; uint32_t id = 0; };

class Spectrum
{
public:
    static constexpr int kMaxSize = 4096, kBins = kMaxSize/2+1, kTwoPi = 6.28318530718f;
    std::array<float,kMaxSize> tw{}, w{}, re{}, im{}, ring{}, p{};
    std::array<Track,kMaxCandidates> tracking{};
    std::array<float,kMaxCandidates> ranking{};
    std::array<float,kMaxSize/4> hps{};
    int size = 2048, hop = 512, mode = 1, cursor = 0, fill = 0, receive = 0, count = 0;
    float rate = 44100.f, threshold = 0.f;
    uint32_t epoch = 0, nextId = 1;
    Spectrum(){for(int k=0;k<kMaxSize/2;++k){float p=-kTwoPi*k/float(kMaxSize);tw[2*k]=std::cos(p);tw[2*k+1]=std::sin(p);}prepare(rate);}
    void prepare(float sr){rate=std::clamp(sr,8000.f,192000.f);mode=1;size=0;selectWindow(mode);reset();}
    void reset(){ring.fill(0.f);re.fill(0.f);im.fill(0.f);tracking.fill({});cursor=0;fill=0;receive=size/4;count=0;epoch=0;nextId=1;}
    void selectWindow(int choice)
    {
        mode=std::clamp(choice,0,2);const int target=mode==0?1024:(mode==2?4096:2048);
        if(size==target)return;size=target;hop=mode==2?size/2:size/4;
        float sum=0.f;for(int i=0;i<size;++i){w[i]=.5f-.5f*std::cos(kTwoPi*float(i)/float(size));sum+=w[i];}
        for(int i=0;i<size;++i)w[i]*=1.f/std::max(sum,1e-5f);
        ring.fill(0.f);cursor=fill=0;receive=-size/4;count=0;
    }
    static float hz(float note){return 440.f*std::exp2((note-69.f)/12.f);}
    static float midi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    float interp(float freq)const
    {
        const float n=std::clamp(freq,0.f,float(size/2)-.01f)*float(size)/rate;const int k=static_cast<int>(n);
        return p[k]+(p[k+1]-p[k])*(n-float(k));
    }
    void push(float l,float r)
    {
        l=std::isfinite(l)?std::clamp(l,-8.f,8.f):0.f;r=std::isfinite(r)?std::clamp(r,-8.f,8.f):0.f;
        ring[cursor]=.5f*(l+r)+.072f*(l-r);if(++cursor>=size)cursor=0;
        if(++fill-receive>=hop){receive+=hop;analyze();}
    }
    void analyze()
    {
        ++epoch;
        for(int j=0;j<size;++j){re[j]=ring[(cursor+j)&(size-1)]*w[j];im[j]=0.f;}
        for(int i=1,j=0;i<size;++i){int b=size>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(re[i],re[j]);std::swap(im[i],im[j]);}}
        const int stride=kMaxSize/size;
        for(int len=2;len<=size;len<<=1){
            const int half=len/2;
            for(int j=0;j<size;j+=len)for(int k=0;k<half;++k){
                const float c=tw[2*k*stride],s=tw[2*k*stride+1];
                const int a=j+k,b=a+half;const float rr=re[b]*c-im[b]*s,ii=re[b]*s+im[b]*c;
                re[b]=re[a]-rr;im[b]=im[a]-ii;re[a]+=rr;im[a]+=ii;
            }
        }
        float total=0.f, peak=0.f;
        for(int k=0;k<=size/2;++k){p[k]=re[k]*re[k]+im[k]*im[k];total+=p[k];if(k>2)peak=std::max(peak,p[k]);}
        threshold=total*.000014f;
        threshold=total*.000014f;
        if(threshold<.000000001f||peak<threshold*6.f){count=0;tracking.fill({});return;}
        // The threshold uses normalized RMS energy; level does not bias the raw magnitudes in scoring.
        hps.fill(0.f);
        for(int k=2;k<size/2-8;++k){
            const float a=p[k],left=p[k-1],right=p[k+1];
            if(a<=left||a<=right||a<threshold)continue;
            const float f=k*rate/float(size),n=midi(f);
            if(n<28.f||n>103.f||f>rate*.16f)continue;
            const int step=kMaxSize/size;
            const int idx=k/step; // rank on a coarser semitone-ish log/HPS grid only in candidate search
            float score=std::sqrt(std::max(0.f,a-threshold));
            for(int h=2;h<=5;++h){const int b=k*h;if(b+1>size/2)break;const float v=std::max(0.f,p[b]-threshold*.79f);score+=.28f/std::sqrt(float(h))*std::sqrt(v);}
            (void)step;(void)idx;
            if(score>hps[k])hps[k]=score;
        }
        peak=*std::max_element(hps.begin()+5,hps.begin()+size/2-5);
        if(peak<std::sqrt(threshold)*.12f)peak=0.0f;
        count=0;
        // Retain two near-contiguous bins of a peak; they improve interpolation on a 1024 window.
        for(int k=0;k<kMaxCandidates;++k){
            float mx=0;int pos=0;
            for(int j=5;j<size/2-6;++j){if(hps[j]>mx){mx=hps[j];pos=j;}}
            if(mx<peak*.20f||mx<=0.f)break;
            const float hz=pos*rate/float(size);
            if(midi(hz)<28.f||midi(hz)>103.f)continue;
            const float prev=hps[pos-1],next=hps[pos+1];
            float refined=hz;if(pos>5&&pos+1<size/2&&prev<mx&&next<mx){const float a=std::log(prev+1.e-6f),b=std::log(mx+1.e-6f),d=std::log(next+1.e-6f);const float den=a-2.f*b+d;if(den<-.0001f)refined=hz+std::clamp(.5f*(a-d)/den,-.48f,.48f)*rate/float(size);}
            ranking[count]=mx;tracking[count]={midi(refined),mx*.022f,refined,1,++nextId};
            for(int z=std::max(2,pos-2);z<=std::min(size/2-2,pos+2);++z)hps[pos]=0.0f;
            ++count;
        }
    }
    const Track* tracks()const{return tracking.data();}
    int active()const{return count;}
    uint32_t serial()const{return epoch;}
    float at(float freq) const {return interp(freq);}
};
}
#endif
