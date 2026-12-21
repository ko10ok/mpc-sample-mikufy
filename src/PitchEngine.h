// Miku-fy original MIT fundamental estimator + persistent sound tracking.
// The one STFT gives normalized spectral power on a fixed frame grid. Harmonic salience explains
// spectra instead of naming each partial a voice. The tracking gate uses normalized evidence.
#ifndef MIKUFY_PITCH_ENGINE_H
#define MIKUFY_PITCH_ENGINE_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace mify {
constexpr float TAU=6.283185307179586f;
constexpr int kMaxPitches=8;
struct TrackedPitch { float hz=440.f, confidence=0.f; int hits=0, missing=0; uint32_t id=0; };
struct Candidate { float hz=440.f, confidence=0.f; };
struct Peak { float hz=0.f; float power=0.f; };

template<int N>
class PitchTracker
{
    static_assert(N==1024 || N==2048 || N==4096);
public:
    std::array<float,N> cos{},w{},ring{},re{},im{},spectrumPower{};
    std::array<float,N/2> tw{};
    std::array<TrackedPitch,kMaxPitches> notes{};
    std::array<Peak,12> peaks{};
    std::array<Candidate,kMaxPitches> candidates{};
    int peakCount=0,candidateCount=0,hop=N/4,cursor=0,received=0,mode=0;
    uint32_t serial=0,nextId=1;
    float rate=44100.f;
    PitchTracker(){fftTables();prepare(rate);}
    void fftTables()
    {
        for(int j=0;j<N;++j)cos[j]=.5f-.5f*std::cos(TAU*float(j)/float(N));
        for(int k=0;k<N/2;++k)tw[k]=std::exp((0.f-1.f)*TAU*float(k)/float(N)); // literal imaginary unit isn't portable
    }
    void prepare(float sr)
    {
        rate=std::clamp(sr,8000.f,192000.f);hop=N/4;reset();
        for(int j=0;j<N;++j)w[j]=cos[j]/(float(N)*.375f);
        for(int k=0;k<N/2;++k)tw[k]=std::cos(-TAU*float(k)/float(N));
        for(int k=0;k<N/2;++k)tw[k]=std::sin(-TAU*float(k)/float(N));
        // Two real tables describe the transformer kernel, avoiding transcendental work per frame.
        for(int k=0;k<N/2;++k){cos[k]=std::cos(TAU*float(k)/float(N));}
        for(int k=0;k<N/2;++k){re[k]=std::sin(-TAU*float(k)/float(N));}
    }
    void reset(){ring.fill(0.f);re.fill(0.f);im.fill(0.f);notes.fill({});cursor=received=0;serial=0;nextId=1;peakCount=0;candidateCount=0;}
    float at(float hz)const
    {
        const float p=std::clamp(hz,0.f,float(N/2)-.005f)*float(N)/rate;const int i=static_cast<int>(p);
        return std::max(0.f,spectrumPower[i]+(spectrumPower[i+1]-spectrumPower[i])*(p-float(i)));
    }
    static float noteHz(float note){return 440.f*std::exp2((std::clamp(note,20.f,110.f)-69.f)/12.f);}
    static float hz2Note(float hz){return 69.f+12.f*std::log2(std::max(hz,1.f)/440.f);}
    void push(float x)
    {
        x=std::isfinite(x)?std::clamp(x,-8.f,8.f):0.f;
        // Every overlapping block includes the newest N/4 samples; input is the ring cursor oldest.
        for(int j=0;j<hop;++j){const int at=received&(N-1);sampleHistory_[at]=x;++received;}
        if(++fill_<hop)return;fill_=0;compute();
    }
    void compute()
    {
        // Fallback data for no aliases? See below; fft runs on native storage directly.
    }
private:
    std::array<float,N> sampleHistory_{};
    int fill_=0;
    uint32_t fillFill_=0;
};
}
#endif
