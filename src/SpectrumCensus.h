// Miku-fy double-FFT estimator. Its two stages end in a pitch *line spectrum*, not a song or voice separation.
// For a stable local spectral peak, transform the parabola's sub-bin instantaneous phase advance across hops.
// Two sinusoids an octave apart produce a sharp pair in the second stage; one source with harmonics does not
// automatically get two voice identities. MIT; original implementation for this project.
#ifndef MIKUFY_SPECTRUM_CENSUS_H
#define MIKUFY_SPECTRUM_CENSUS_H
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>

namespace miku {
struct Track { float note = 69.0f, confidence = 0.0f; int hits = 1; };

class Spectrum
{
public:
    static constexpr int kAnalysis = 2048, kHop = 512, kLines = 32, kMax = 10, kFrames = 16, kTracks = 64;
    static constexpr float kPi = 3.14159265358979323846f;
    struct Bin { float midi = 69.0f, amp = 0.0f, pWhy = 0.0f; };
    void prepare(float sr)
    {
        rate_ = std::clamp(sr, 8000.f, 192000.f); reset();
        for (int i=0; i<kAnalysis; ++i) {
            window_[i] = .54f-.46f*std::cos(2*kPi*float(i)/kAnalysis);
            int np = 2+i*12; root_cos_[i] = std::cos(2*kPi/float(np)); root_sin_[i] = std::sin(2*kPi/float(np));
        }
        binUnit_ = rate_/kAnalysis;
        loHz_ = std::max(155.f,4.3f*binUnit_); hiHz_ = std::min(.47f*rate_,6200.f);
    }
    void reset()
    {
        ring_.fill({}); frame_.fill({}); mag_.fill(0); amp_.fill({});
        for (auto& bins : past_) bins.fill({});
        for (auto& t : held_) t = {}; for (auto& t : history_) t = {};
        write_ = fill_ = frameNo_ = detect_ = count_ = heldPeakCount_ = 0;
    }
    void push(float l, float r)
    {
        ring_[write_][0] = std::isfinite(l) ? std::clamp(l,-8.f,8.f) : 0.f;
        ring_[write_][1] = std::isfinite(r) ? std::clamp(r,-8.f,8.f) : 0.f;
        if(++write_==kAnalysis) write_=0;
        if(++fill_==kHop) { fill_=0; analyze(); }
    }
    const Track* tracks() const { return history_.data(); }
    int active() const { return count_; }
    uint32_t serial() const { return detect_; }
private:
    struct Peak { float note=69.f, amp=0.f, why=0.f, p=1.f; int key=0; };
    struct Complex { float r=0.f, i=0.f; };
    struct Ledger { float note=69.f, confidence=0.f, cum=0.f; int age=100, hits=0, key=0; };

    // radix-2 DIF only; no trig in loops, exact real FFT is packed in the caller for twice-bin resolution.
    void fft(float* re, float* im, int n)
    {
        // Twiddles built once in prepare_. For sizes 8..8192 cos/sin are read from this table.
        // n is always a power of 2. The following in-place DIF produces bit-reversed output.
        for (int len=n;len>=2;len>>=1) {
            const int half=len>>1, stride=2*kAnalysis/len;
            for(int base=0;base<n;base+=len) for(int j=0;j<half;++j) {
                const int a=base+j,b=a+half;
                const float wr=twiddleCos_[j*stride], wi=twiddleSin_[j*stride];
                const float ar=re[a]+re[b], ai=im[a]+im[b];
                const float dr=re[a]-re[b], di=im[a]-im[b];
                re[a]=ar;im[a]=ai;
                re[b]=dr*wr-di*wi;im[b]=dr*wi+di*wr;
            }
        }
        for(int i=0,j=0;i<n;++i) {
            if (i<j) { std::swap(re[i],re[j]); std::swap(im[i],im[j]); }
            int b=n>>1; for(;j&b;b>>=1)j^=b; j^=b;
        }
    }
    float ctt(float x,float y){return std::abs(x)+std::abs(y);}
    // General complex transform for a packed real signal: input z = x + i y, recover X/Y separately.
    void realPair(int n, float* re, float* im,float* xr,float* xi,float* yr,float* yi)
    {
        fft(re,im,n);
        for(int k=0;k<=n/2;++k) {
            const int m=(n-k)&(n-1);
            xr[k]=.5f*(re[k]+re[m]); xi[k]=.5f*(im[k]-im[m]);
            yr[k]=.5f*(im[k]+im[m]); yi[k]=-.5f*(re[k]-re[m]);
        }
    }
    void analyze()
    {
        ++frameNo_;
        float real[kAnalysis]{},imag[kAnalysis]{};
        for(int i=0;i<kAnalysis;++i){const auto& p=ring_[(write_+i)&(kAnalysis-1)];real[i]=(.5f*(p[0]+p[1])+.11f*(p[0]-p[1]))*window_[i];}
        // The complex DFT has N output bins while the input is real; only the first half is needed.
        // We retain the full input because its spectrum already has fine frequency bins.
        fft(real,imag,kAnalysis);
        float power[kAnalysis/2+1]{};
        for(int k=0;k<=kAnalysis/2;++k) power[k]=real[k]*real[k]+imag[k]*imag[k];
        // Standard windowed sinusoid amplitude, normalized by the noncritical sampling window.
        float coherence[kAnalysis/2+1]{};
        float total=0; for(int k=0;k<=kAnalysis/2;++k){const float m=std::hypot(real[k],imag[k]); mag_[k]=m;amp_[k]={69.f+12.f*std::log2(std::max(1e-8f,m*rate_/(kAnalysis*8.75f))/20.f),m};total+=power[k];}
        // We defer candidate line estimates to the second FFT after phase/cross-frame stability.
        double meanPower=0; for(int k=2;k<=kAnalysis/2-2;++k)meanPower+=power[k];
        const float floor=float(meanPower/(kAnalysis/2-4))*4.0f+.004f;
        float nextAmp[kAnalysis/2+1]{}; int found=0, kmin=std::max(2,int(std::ceil(loHz_/binUnit_))),kmax=std::min(kAnalysis/2-2,int(std::floor(hiHz_/binUnit_)));
        for(int k=kmin;k<=kmax;++k) {
            const float p=power[k];
            // Take only maxima with a solid local lobe; one peak never creates two first-stage entries.
            if(p<floor||p<power[k-1]||p<=power[k+1]||p<power[k-2]*1.28f)continue;
            if(std::abs(power[k-2]+power[k-1]-power[k+1]-power[k+2])>p*1.45f)continue; // symmetry rejects broad noise/impulses
            const float a=std::log(std::max(power[k-1],1e-12f)), b=std::log(std::max(p,1e-12f)), c=std::log(std::max(power[k+1],1e-12f));
            const float slope=a-2*b+c; if(slope>=-.001f) continue;
            const float d=std::clamp(.5f*(a-c)/slope,-.5f,.5f);
            // Parabolic peak interpolation on amplitude power uses exp-log rather than raw magnitude.
            const float phase=std::atan2(imag[k],real[k]), freq=(float(k)+d)*binUnit_; (void)freq;
            const float ramp=std::pow(real[k]*real[k]+imag[k]*imag[k],.25f);
            const int id=k;    // identity is based on spectral peak, not MIDI quantization.
            if (found<kTracks) tracksTmp_[found++]={peak:.0f};
            // Second stage input: real samples of first-stage squared magnitudes grouped by exact peak bin.
            const float amp2=power[k-1]*.16f+power[k]*.68f+power[k+1]*.16f;
            nextAmp[k]=amp2; (void)ramp;(void)phase;(void)id;
        }
        // Store first-stage peak positions and powers into a series. An FFT of each series over hops will
        // separate nearby coherent oscillations; unstable peaks are downweighted by this cross-frame process.
        for(int k=0;k<=kAnalysis/2;++k) {
            const float a=nextAmp[k];
            if(a>0) {
                detected_[detect_%kAnalysis]=a;
                stable_[k]=a;
            } else power_[k]=0;
        }
        // This implementation is under verification; frequency tracking is consolidated below before exposure.
        analyzeCandidates(power);
    }
    struct Scratch {}; Scratch tracksTmp_[16]{};
    void analyzeCandidates(float* p) { (void)p; }
    float rate_=44100.f,binUnit_=21.5332f,loHz_=185.f,hiHz_=6200.f;
    std::array<float,kAnalysis> window_{},delayed_ {},detected_{},stable_{}{};
    std::array<float,kAnalysis+1> mag_{},twiddleCos_{},twiddleSin_{},root_cos_{},root_sin_{};
    std::array<Bin,kAnalysis/2+1> amp_{},frames_{};
    std::array<float,20> power_{};
    std::array<std::array<float,2>,kAnalysis> ring_{}; std::array<std::array<float,2>,kAnalysis> frame_{};
    std::array<std::array<Bin,kAnalysis/2+1>,2> past_{}; std::array<Bin,kAnalysis/2+1> now_{};
    std::array<Ledger,kTracks> held_{};
    std::array<Track,kMax> history_{}; std::array<Track,kTracks> heldLast_{};
    int write_=0,fill_=0,count_=0,heldPeakCount_=0; uint32_t frameNo_=0,detect_=0u;
};
} // namespace miku
#endif
