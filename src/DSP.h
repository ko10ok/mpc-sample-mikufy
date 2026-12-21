// Miku-fy original MIT realtime engine. Spectral propositions and harmonic fitting are analysis only.
#ifndef MIKUFY_DSP_H
#define MIKUFY_DSP_H
#include "mpc_plugin.h"
#include "dsp/smoother.h"
#include "dsp/math.h"
#include "MikuFyVoices.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <cstring>
#include <vector>

namespace mify {

// 1024..4096 selected size and stride, memoized FFT power every 128 frames.
class FundamentalAnalysis
{
public:
    static constexpr int kCap = 4096, kSlots = 8, kTwoPi = 6.28318530718f;
    std::array<float,kCap> w{}, ir{}, il{}, ri{}, ii{}, p{}, pole{};
    std::array<float,kCap> tw{}, wr{}, wi{};
    std::array<float,kCap/2+1> phase{};// phase vocoder center freqs
    std::array<float,kSlots> prevPhase{}; // not used for source assignment
    float rate = 44100.f, ppc = 1.f;
    int size = 2048, hop = 512, mask = 2047, write = 0, fill = 0, rx = 0, picked = 0, mode = 0, count = 0, nextId = 0;
    std::array<float,kSlots> notes{}, strengths{};
    void prepare(float sampleRate)
    {
        rate=std::clamp(sampleRate,8000.f,192000.f); ir.fill(0);il.fill(0);ri.fill(0);tw.fill(0);wi.fill(0);
        size=2048;mask=2047;write=0;fill=rx=0;count=nextId=picked=0;notes.fill(0);strengths.fill(0);
        for(int k=0;k<kCap/2;++k){const float a=-kTwoPi*k/kCap;tw[2*k]=std::cos(a);wi[2*k]=std::sin(a);}
        setSize(0);reset();
    }
    void reset(){write=fill=0;rx=size/4;nextId=0;count=0;picked=0;notes.fill(0);strengths.fill(0);}
    void setSize(int option)
    {
        static constexpr int sizes[]={1024,2048,4096}; option=std::clamp(option,0,2);
        size=sizes[option];mask=size-1;hop=size/4;float s=0;
        for(int j=0;j<size;++j){w[j]=.5f-.5f*std::cos(kTwoPi*float(j)/float(size));s+=w[j];}
        ppc=1.f/(s*s);mode=option;rx=fill; write=0;
    }
    static float hz(float note){return mify::Hz(note);}
    static float midi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    float at(float f)const
    {
        const float x=std::clamp(f,1.f,float(size)/2+.466f)*float(size)/rate;
        const int k=static_cast<int>(x);const float frac=x-float(k);
        return p[std::min(size/2,k)]*(1-frac)+p[std::min(size/2,k+1)]*frac;
    }
    void push(float l,float r)
    {
        const float a=std::isfinite(l)?std::clamp(l,-8.f,8.f):0.f,b=std::isfinite(r)?std::clamp(r,-8.f,8.f):0.f;
        const int slot=write&mask;
        ir[slot]=(.5f*(a+b)+.074f*(a-b))*w[slot];il[slot]=0;ri[slot]=0;ii[slot]=0;
        if(++write>=size)write=0;
        if(++fill-rx>=hop) {rx=fill;compute();}
    }
    void compute()
    {
        constexpr int n=kCap;
        for(int i=1,j=0;i<size;++i){int b=size>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(ir[i],ir[j]);std::swap(ii[i],ii[j]);}}
        const int stride=kCap/size;
        for(int len=2;len<=size;len<<=1){
            const int half=len/2;
            for(int j=0;j<size;j+=len)for(int k=0;k<half;++k){
                const int q=k*stride;const float c=tw[2*q],s=wi[2*q];
                const int odd=j+k+half;const float a=ir[odd]*c-ii[odd]*s,b=ir[odd]*s+ii[odd]*c;
                ir[odd]=ir[j+k]-a;ii[odd]=ii[j+k]-b;ir[j+k]+=a;ii[j+k]+=b;
            }
        }
        float total=0,mx=0;
        for(int k=0;k<=size/2;++k){const float real=ir[k],imag=ii[k];p[k]=(real*real+imag*imag)*ppc;if(k>2)total+=p[k];mx=std::max(mx,p[k]);}
        if(!(mx>1.e-4f)||!(total>1.e-5f)){count=picked=0;notes.fill(0);strengths.fill(0);return;}
        const float noise=total*.000019f;
        std::array<float,kSlots> freq{};picked=0;
        // Fast HPS local maxima: pitch candidates (not final spectral assignments), uniform by log frequency.
        float maxScore=0;
        for(int k=1;k<size/2;++k){if(p[k]>=p[k-1]&&p[k]>p[k+1])mx=std::max(mx,p[k]);}
        // Integer harmonic peaks rank fundamentals instead of individually matching every overtone.
        for(int k=3;k<size/2;++k){
            if(p[k]<p[k-1]||p[k]<=p[k+1]||p[k]<std::max(noise,mx*.004f))continue;
            const float f=k*rate/float(size);
            if(f<60.f||f>rate*.15f)continue;
            float support=0,norm=0;
            for(int h=1;h<=4&&k*h<=size/2;++h){float sharp=std::max(0.f,p[k*h]-.46f*std::min(p[k*h-1],p[k*h+1])-noise);support+=std::sqrt(sharp)/(.85f+.15f*h);norm+=1.f/(.85f+.15f*h);}
            const float sc=support/norm;
            if(sc>maxScore)maxScore=sc;
            if(sc>=.026f) {
                bool dup=false;for(int j=0;j<picked;++j)if(std::abs(midi(f/freq[j]))<.57f)dup=true;
                if(!dup)freq[picked++]=f;
            }
        }
        (void)maxScore;
        // Exact harmonic least-squares: phase-blind main-lobe centroid, not samples or pitch grid.
        // Every candidate is then validated by the fundamental's own presence and support.
        std::array<float,kSlots> residual{},energy{};
        for(int k=0;k<=size/2;++k)residual[k]=std::max(0.f,p[k]-noise);
        int proven=0;
        for(int j=0;j<picked&&proven<kSlots;++j){
            const int base=std::max(2,static_cast<int>(std::floor(freq[j]*size/rate)));
            const int c=base+1;
            if(c+1>size/2)continue;
            // Interpolated local maximum about the fundamental. Candidate frequency from rank grid is coarse.
            const float main=p[c]-std::min(p[c-1],p[c+1]);
            if(main<noise*.84f)continue;
            const float energyFactor=std::sqrt(main*rate); // strength scaling for 0.1 peak sinusoidal input
            // Filter only when enough harmonics agree with a fundamental. Sharing lines is an explicit estimate.
            float shared=0,independent=0;
            for(int h=1;h<=4&&c*h<size/2;++h){float line=std::max(0.f,residual[c*h]);if(line>noise)shared+=line/(1.f+.17f*h);independent+=p[c*h]/(1.f+.17f*h);}
            const float pur=.46f+std::min(.37f,std::max(0.f,(shared/(independent+1.e-8f)-.44f))*.63f);
            if(pur<.445f)continue;
            float current=std::max(0.f,p[std::min(size/2,c)]-noise)*.0054f*energyFactor;
            strengths[proven]=std::clamp(current,.001f,1.f);notes[proven]=midi(freq[j]);++proven;
        }
        count=proven;
        (void)phase;(void)prevPhase;(void)pole;(void)wr;(void)wi;(void)poly;
    }
private:
    int poly=0;
};
}
#endif
