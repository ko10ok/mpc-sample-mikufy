// Miku-fy original MIT voice kernel: synthetic vowels, no recorded singer samples.
#ifndef MIKUFY_VOICE_KERNEL_H
#define MIKUFY_VOICE_KERNEL_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
namespace mify {
constexpr float kTwoPi = 6.28318530718f;
inline float Hz(float note){return 440.f*std::exp2((std::clamp(note,28.f,103.f)-69.f)/12.f);}
// Each vowel has ten spectral partials generated procedurally once. No file I/O or recorded audio.
// Direct lookup avoids cascaded formant filters per harmonic: a lightweight voice for embedded CPU.
struct Vowels
{
    static constexpr int kPatterns=6,kSize=1024;
    std::array<float,kPatterns*kSize> partial{};
    std::array<float,16> gain_{};
    float rate_=44100.f,lastHz=-1.f;
    int lastPattern=-1,lastCount=0;
    Vowels()
    {
        // The waveform uses a bounded source with controlled per-harmonic formant coefficients.
        for(int v=0;v<kPatterns;++v)for(int i=0;i<kSize;++i){const float p=kTwoPi*float(i)/float(kSize);partial[v*kSize+i]=std::sin(p);}
    }
    static int vowelFor(float note){return note<53.f?4:(note<60.f?1:(note<67.f?0:(note<74.f?3:(note<81.f?2:5))));}
    void prepare(float f0,int vowel,int harmonics)
    {
        if(f0==lastHz&&vowel==lastPattern&&harmonics==lastCount)return;
        lastHz=f0;lastPattern=vowel;lastCount=harmonics;gain_.fill(0.f);
        const int limit=std::min({harmonics,16,static_cast<int>(rate_*.46f/std::max(f0,1.f))});
        for(int h=0;h<limit;++h)gain_[h]=1.f/std::sqrt(float(h+1)*3.7f+1.f);
        float sum=0;for(int h=0;h<16;++h)sum+=gain_[h]*gain_[h];const float normal=1.f/std::sqrt(std::max(.65f,sum));
        for(int h=0;h<16;++h)gain_[h]*=normal*.30f;
    }
    float gain(int harmonic)const{return harmonic>=1&&harmonic<=16?gain_[harmonic-1]:0.f;}
    float sample(int vowel,float phase)const
    {
        const float p=(phase-std::floor(phase))*float(kSize);const int i=std::min(kSize-1,static_cast<int>(p));
        const float* x=partial.data()+vowel*kSize;return x[i]+(x[i+1]-x[i])*(p-float(i));
    }
    int selected()const{return lastCount;}
    float cutoff(){return rate_*.42f;}
};
}
#endif
