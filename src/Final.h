// Miku-fy original MIT: exact coherent frequency-domain candidate scoring. No per-harmonic FFTs.
// Peak (not musical-note-grid) frequency is combined with a normalized harmonic multi-peak score.
#ifndef MIKUFY_FINAL_HARMONY_H
#define MIKUFY_FINAL_HARMONY_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
namespace mfy {
constexpr float kTurn=6.283185307179586f;
struct Pitch {float hz=440.f,confidence=0.f;int age=0,gap=0;uint32_t id=0;};
inline float hzOfNote(float n){return 440.f*std::exp2((std::clamp(n,28.f,103.f)-69.f)/12.f);}
inline float noteOfHz(float hz){return 69.f+12.f*std::log2(std::max(1.f,hz)/440.f);}
template<int N> class CoherentMeter
{
    static_assert(N==1024||N==2048||N==4096);
public:
    static constexpr int kSlots=8;
    std::array<float,N> input{},window{},co{},si{},re{},im{},power{};
    std::array<Pitch,kSlots> tracked{},pending{};
    int cursor=0,ready=0,hop=N/4,count=0;
    uint32_t frame=0,nextId=1;
    float rate=44100.f;
    CoherentMeter(){prepare(rate);}
    void prepare(float sr)
    {
        rate=std::clamp(sr,8000.f,192000.f);
        for(int i=0;i<N/2;++i){co[i]=std::cos(kTurn*float(i)/float(N));si[i]=std::sin(kTurn*float(i)/float(N));}
        for(int i=0;i<N;++i)window[i]=.5f-.5f*std::cos(kTurn*float(i)/float(N));
        reset();
    }
    void reset(){input.fill(0.f);re.fill(0.f);im.fill(0.f);power.fill(0.f);tracked.fill({});pending.fill({});cursor=ready=count=frame=0;nextId=1;}
    float at(float hz)const
    {
        const float x=std::clamp(hz,0.f,float(N/2)-.01f)*float(N)/rate;const int i=static_cast<int>(x);
        return std::max(0.f,power[i]+(power[i+1]-power[i])*(x-float(i)));
    }
    void push(float x)
    {
        input[cursor]=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;++cursor;if(cursor==N)cursor=0;
        if(++ready>=hop){ready=0;analyze();}
    }
    void analyze()
    {
        ++frame;
        for(int i=0;i<N;++i){re[i]=input[(cursor+i)&(N-1)]*window[i];im[i]=0.f;}
        // A stage-local next buffer sustains the FFT. The destination is never also its own source.
        std::array<float,N> realA=re,realB{},imagA{},imagB{};
        for(int len=N;len>=2;len>>=1){
            const int half=len>>1,stride=N/len;
            for(int off=0;off<N;off+=len)for(int j=0;j<half;++j){
                const int a=off+j,b=a+half;const float c=co[j*stride],s=si[j*stride];
                const float sumR=realA[a]+realA[b],sumI=imagA[a]+imagA[b],differenceR=realA[a]-realA[b],differenceI=imagA[a]-imagA[b];
                realB[a]=sumR;realB[b]=differenceR*c-differenceI*s;imagB[a]=sumI;imagB[b]=differenceR*s+differenceI*c;
            }
            realA=realB;imagA=imagB;
        }
        power.fill(0.f);
        for(int j=0;j<N;++j)power[j]=realA[j]*realA[j]+imagA[j]*imagA[j];
        identify();
    }
    void identify()
    {
        // Harmonic energies are evaluated directly from the mixed signal. No MIDI number is substituted for hz.
        std::printf("spectrum P%g,%g,%g,%g,%g\n",power[10],power[20],power[21],power[102],power[512]);
        std::array<Pitch,kSlots> found{};
        for(int i=0;i<kSlots;++i){found[i]={};}
        int n=0;
        for(int bin=3;bin<N/2-2&&n<kSlots;++bin){
            if(power[bin]<=power[bin-1]||power[bin]<=power[bin+1]||power[bin]<.00001f)continue;
            const float a=std::log(power[bin-1]),b=std::log(power[bin]),c=std::log(power[bin+1]),den=a-2.f*b+c;if(den>-.000001f)continue;
            const float delta=std::clamp(.5f*(a-c)/den,-.49f,.49f),hz=(float(bin)+delta)*rate/float(N);
            if(hz<55.f||hz>rate*.15f)continue;
            bool duplicate=false;for(int k=0;k<n;++k)if(std::abs(noteOfHz(found[k].hz)-noteOfHz(hz))<.40f)duplicate=true;
            if(duplicate)continue;
            const float gain=.5f+.5f*std::cos(kTurn*delta/float(N));const float amp=std::sqrt(power[bin])/gain;
            // Normalized coherent harmonic sum over actual peaks (not spectrum bins): reject isolated noise peaks.
            float energy=0;for(int h=1;h<=5&&hz*h<rate*.23f;++h){const float v=at(hz*h)/std::max(power[bin],1e-10f);energy+=std::sqrt(std::min(1.f,v))*(h==1?1.f:(h==2?.63f:(h==3?.38f:(h==4?.2f:.12f))));}
            const float confidence=std::clamp(energy*.47f-1.28f,0.f,1.f);
            if(frame==40)std::printf("candidate Hz %g energy %g conf %g\n",hz,energy,confidence);
            if(confidence<.075f)continue;
            found[n++]={hz,confidence,1,0,0};
        }
        // Select distinct candidates by total coherent evidence, not by first bin in the scan order.
        std::sort(found.begin(),found.begin()+n,[](const auto& a,const auto& b){return a.confidence>b.confidence;});
        std::array<Pitch,kSlots> kept{};int total=0;
        for(int i=0;i<n&&total<kSlots;++i){
            bool duplicate=false;for(int k=0;k<total;++k)if(std::abs(noteOfHz(kept[k].hz)-noteOfHz(found[i].hz))<.47f)duplicate=true;
            if(!duplicate)kept[total++]=found[i];
        }
        std::array<Pitch,kSlots> next{};std::array<bool,kSlots> used{};int m=0;
        for(int i=0;i<total;++i){
            int match=-1;float distance=.75f;
            for(int k=0;k<kSlots;++k)if(tracked[k].id&&tracked[k].age>0&&!used[k]){
                const float d=std::abs(noteOfHz(tracked[k].hz)-noteOfHz(kept[i].hz));if(d<distance){distance=d;match=k;}
            }
            if(match<0){next[m++]={kept[i].hz,kept[i].confidence,1,0,0};}
            else{const auto& old=tracked[match];next[m++]={old.hz+(kept[i].hz-old.hz)*.38f,old.confidence*.55f+kept[i].confidence*.45f,old.age+1,0,old.id};used[match]=true;}
        }
        for(int k=0;k<kSlots&&m<kSlots;++k)if(tracked[k].id&&!used[k]){next[m]=tracked[k];++next[m].gap;if(next[m].gap>0)next[m].confidence*=.89f;++m;}
        for(int i=0;i<m;++i)if(next[i].id==0){
            for(int k=0;k<kSlots;++k)if(pending[k].id==0&&pending[k].age>0&&std::abs(noteOfHz(pending[k].hz)-noteOfHz(next[i].hz))<.55f){next[i].id=nextId++;pending[k].age=0;break;}
        }
        tracked=next;
        for(int k=0;k<kSlots;++k)if(tracked[k].age==1){pending[k].hz=tracked[k].hz;pending[k].age=1;}
        for(int k=0;k<kSlots;++k)if(pending[k].age>0){bool repeated=false;for(auto& t:tracked)if(t.age==1&&t.id&&std::abs(noteOfHz(t.hz)-noteOfHz(pending[k].hz))<.55f)repeated=true;if(!repeated)pending[k].age=0;}
        count=0;for(auto& t:tracked)if(t.id&&t.age>1&&t.gap<5)++count;
    }
};
}
#endif
