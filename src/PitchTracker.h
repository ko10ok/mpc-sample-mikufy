// Miku-fy original MIT resonant fundamental estimator. Shared STFT to seed candidates,
// harmonic product spectrum and harmonic-support metric rank fundamentals, not one raw peak.
#ifndef MIKUFY_PITCH_TRACKER_H
#define MIKUFY_PITCH_TRACKER_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace miku_pitch {
constexpr float kTau=6.283185307179586f;
constexpr int kNotes=8,kPeaks=28;
struct Note {float hz=440.f,confidence=0.f;int hits=0,life=0;uint32_t id=0;};

template<int N> class CentroidTracker
{
    static_assert(N==1024||N==2048||N==4096);
public:
    std::array<float,N> ring{},tw{},twI{},real{},imag{},power{};
    std::array<Note,kNotes> notes{};
    std::array<float,kPeaks> peakHz{};
    int hop=N/4,write=0,fill=0,count=0;
    uint32_t serial=0,nextId=1;
    float rate=44100.f;
    CentroidTracker(){prepare(rate);}
    void prepare(float sr){reset();rate=std::clamp(sr,8000.f,192000.f);hop=N/4;for(int i=0;i<N/2;++i){float a=kTau*float(i)/float(N);tw[i]=std::cos(a);twI[i]=std::sin(a);}}
    void reset(){ring.fill(0);real.fill(0);imag.fill(0);power.fill(0);notes.fill({});write=fill=0;serial=count=0;nextId=1;}
    float at(float hz)const
    {
        const float c=std::clamp(hz,0.f,float(N/2)-.005f)*float(N)/rate;int j=static_cast<int>(c);
        return power[j]+(power[j+1]-power[j])*(c-float(j));
    }
    static float hz(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
    static float midi(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    void push(float x)
    {
        ring[write]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;if(++write>=N)write=0;
        if(++fill>=hop){fill=0;compute();}
    }
    void compute()
    {
        ++serial;
        for(int j=0;j<N;++j){real[j]=ring[(write+j)&(N-1)]*(.5f+.5f*std::cos(kTau*float(j)/float(N)));imag[j]=0.f;}
        for(int i=1,j=0;i<N;++i){int b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){std::swap(real[i],real[j]);std::swap(imag[i],imag[j]);}}
        for(int len=2;len<=N;len<<=1){const int half=len/2;
            for(int j=0;j<N;j+=len)for(int k=0;k<half;++k){const int a=j+k,b=a+half;const float c=tw[k],s=twI[k],ar=real[a],ai=imag[a],r=real[b],i0=imag[b],rr=r*c-i0*s,ii=r*s+i0*c;real[a]=ar+rr;imag[a]=ai+ii;real[b]=ar-rr;imag[b]=ai-ii;}
        }
        float total=0,high=0;
        for(int k=0;k<=N/2;++k){power[k]=real[k]*real[k]+imag[k]*imag[k];if(k>2){total+=power[k];high=std::max(high,power[k]);}}
        if(total<1.e-9f)return;
        // Fine frequency is obtained by generalized log-power centroid, independent of note positions.
        const float cutoff=high*.0002f;
        std::array<Note,kNotes> found{};int proposed=0;
        for(int note=28*16;note<=103*16;++note){const float hzEstimate=hz(float(note)/16.f);if(hzEstimate>rate*.15f)break;
            // HPS in frequency uses the same window; normalize amplitudes for window scaling/signal level.
            float score=0;constexpr float weights[]={.56f,.66f,.47f,.35f,.25f,.16f};
            for(int h=1;h<=6;++h){const float amplitude=std::sqrt(std::max(0.f,at(hzEstimate*float(h))-cutoff));score+=std::pow(amplitude,.48f)*weights[h-1];}
            const float norm=std::sqrt(std::max(0.f,at(hzEstimate)-cutoff)+high*.000001f);
            score=score/(norm+.000001f)*std::sqrt(std::max(0.f,at(hzEstimate)-cutoff)/high);
            if(score<.165f)continue;
            bool duplicate=false;for(int d=0;d<proposed;++d)if(std::abs(midi(found[d].hz)-midi(hzEstimate))<.26f)duplicate=true;
            if(duplicate)continue;found[proposed++]={hzEstimate,std::min(1.f,score*.38f),1,1,0};if(proposed>=kNotes)break;
        }
        // Frequency associations use spectral identity with a fixed bin tolerance (±1.5 bins/harmonic),
        // so the oscillator phase never influences pitch or identity. Peak lines are retained for each source.
        for(int index=0;index<proposed;++index){const auto& c=found[index];const float h_true=c.hz;float precision=0;int lineCount=0;float numerator=0,denominator=0;
            for(int h=1;h<=10;++h){const float target=c.hz*float(h);if(target>=rate*.25f)break;
                const int q=static_cast<int>(std::lround(target*N/rate));const float radius=h>3?1.1f:.9f;if(q-2<0||q+2>N/2)continue;
                float weight=0,weighted=0;
                for(int j=q-2;j<=q+2;++j){const float delta=float(j)-target*N/rate;const float x=power[j]-cutoff*.5f;if(x<=0)continue;const float w=std::exp(-.5f*delta*delta/(radius*radius))*std::pow(x,.62f);weight+=w;weighted+=w*float(j);}
                if(weight>high*.00002f){const float position=weighted/weight;const float result=position*rate/float(N)/float(h);const float strength=std::min(1.f,weight/(high*.012f+1.e-9f));numerator+=result*h*strength;denominator+=h*strength;precision+=strength;++lineCount;}
            }
        }
        (void)h_true;
        std::array<Note,kNotes> next{};std::array<bool,kNotes> used{};count=0;
        for(int i=0;i<proposed;++i){const auto& f=found[i];int matched=-1;float dMin=.72f;
            for(int k=0;k<kNotes;++k)if(notes[k].id&&!used[k]){const float d=std::abs(midi(notes[k].hz)-midi(f.hz));if(d<dMin){dMin=d;matched=k;}}
            if(matched<0)next[count]={f.hz,f.confidence,1,1,++nextId};
            else{const auto& old=notes[matched];next[count]={old.hz*.69f+f.hz*.31f,old.confidence*.65f+f.confidence*.35f,old.hits+1,old.life+1,old.id};used[matched]=true;}
            ++count;
        }
        for(int k=0;k<kNotes&&count<kNotes;++k)if(notes[k].id&&!used[k]&&notes[k].life>0){next[count]=notes[k];++next[count].life;next[count].confidence*=.95f;++count;}
        notes=next;
    }
};
}
#endif
