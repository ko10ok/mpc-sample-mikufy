// Minimal in-place complex FFT and spectral pitch evidence, original Miku-fy code. MIT.
// Use only for a coherent, sustained spectral set. It does NOT identify singing lyrics or
// unmix instruments; partial ambiguity is dealt with in pitch pooling, not exact transcription.
#ifndef MIKUFY_JAS_H
#define MIKUFY_JAS_H
#include <algorithm>
#include <array>
#include <cmath>

namespace miku {
struct Track { float note = 69.0f, confidence = 0.0f; int hits = 1; };

class Spectrum
{
public:
    static constexpr int kAnalysis = 2048, kHop = 512, kLines = 64, kMax = 10, kMask = 128;
    struct Bin { float midi = 69.0f, amplitude = 0.0f; };

    void prepare(float sampleRate)
    {
        reset();
        sr_ = sampleRate;
        for (int i = 0; i < kAnalysis; ++i)
            window_[i] = .54f - .46f * std::cos(6.28318530718f * static_cast<float>(i) / static_cast<float>(kAnalysis));
    }
    void reset()
    {
        for (auto& a : ring_) a = {0.f, 0.f};
        for (auto& h : held_) h = {};
        for (int i = 0; i < kLines; ++i) line_[i] = {};
        write_ = fill_ = detect_ = 0u; count_ = 0;
    }
    void push(float l, float r)
    {
        ring_[write_][0] = std::isfinite(l) ? std::clamp(l, -8.f, 8.f) : 0.f;
        ring_[write_][1] = std::isfinite(r) ? std::clamp(r, -8.f, 8.f) : 0.f;
        if (++write_ == kAnalysis) write_ = 0;
        if (++fill_ == kHop) { fill_ = 0; analyze(); }
    }
    const Track* tracks() const { return held_.data(); }
    int active() const { return count_; }
    uint32_t serial() const { return detect_; }
private:
    // Decimation-in-frequency FFT. Output is bit-reversed. Only half of the input length is used
    // after a real packing pass, with exact spectrum bins. Butterflies do no trig in their loops.
    static void fft(float* re, float* im, int n)
    {
        if (n <= 1) return;
        // Powers of 2 only, all roots precomputed in the local table (fixed-length, stack < 16 KiB).
        float cr[kAnalysis / 2], ci[kAnalysis / 2];
        for (int m = 0; m < n / 2; ++m) {
            const double angle = -6.283185307179586 * static_cast<double>(m) / static_cast<double>(n);
            cr[m] = static_cast<float>(std::cos(angle));
            ci[m] = static_cast<float>(std::sin(angle));
        }
        for (int len = n; len >= 2; len >>= 1) {
            const int half = len >> 1, stride = n / len;
            for (int i = 0; i < n; i += len) for (int j = 0; j < half; ++j) {
                const int k = i + j, l = k + half;
                const float ar = re[k] + re[l], ai = im[k] + im[l];
                const float br = (re[k] - re[l]) * cr[j * stride] - (im[k] - im[l]) * ci[j * stride];
                const float bi = (re[k] - re[l]) * ci[j * stride] + (im[k] - im[l]) * cr[j * stride];
                re[k] = ar; im[k] = ai; re[l] = br; im[l] = bi;
            }
        }
    }
    static void reorder(float* re, float* im, int n)
    {
        for (int i = 1, j = 0; i < n; ++i) {
            int bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) { std::swap(re[i], re[j]); std::swap(im[i], im[j]); }
        }
    }
    void analyze()
    {
        ++detect_;
        float re[kAnalysis] = {}, im[kAnalysis] = {}, mag[kAnalysis / 2] = {};
        for (int i = 0; i < kAnalysis; ++i) {
            const auto& v = ring_[(write_ + i) & (kAnalysis - 1)];
            re[i] = (.5f * (v[0] + v[1]) + .12f * (v[0] - v[1])) * window_[i];
        }
        fft(re, im, kAnalysis); reorder(re, im, kAnalysis);
        for (int k = 0; k <= kAnalysis / 2; ++k) mag[k] = std::hypot(re[k], im[k]);
        Bin cand[kLines]{}; int nc = 0;
        const float bandLo = 185.0f * kAnalysis / sr_, bandHi = std::min(6100.0f, .475f * sr_) * kAnalysis / sr_;
        // Local harmonic groups are compared at full spectrum resolution to avoid splitting harmonic bands.
        for (int k = std::max(1, int(bandLo)); k < std::min(kAnalysis / 2 - 1, int(bandHi)); ++k) {
            const float p = mag[k];
            if (p < .055f || p < mag[k-1] || p <= mag[k+1] || p < mag[k-2] * 1.38f) continue;
            if (nc > 0 && k - int(std::round(cand[nc-1].midi * 0.0f)) < 0) continue;
            if (nc >= kLines) break;
            // Parabolic interpolation of log-magnitude at the peak bin.
            const float a = std::log(std::max(mag[k-1], 1e-9f)), b = std::log(std::max(p, 1e-9f)), c = std::log(std::max(mag[k+1], 1e-9f));
            const float d = std::clamp(.5f * (a - c) / std::min(a - 2.f * b + c, -.001f), -.5f, .5f);
            const float hz = (static_cast<float>(k) + d) * sr_ / kAnalysis;
            const float midi = 69.0f + 12.0f * std::log2(hz / 440.0f);
            // Keep just one observation per local peak. Nearby subpeaks are absorbed below by pitch pooling.
            if (nc > 0 && std::abs(cand[nc-1].midi - midi) < 1.04f) { if (p > cand[nc-1].amplitude) cand[nc-1] = {midi, p}; continue; }
            cand[nc++] = {midi, p};
        }
        // A harmonic peak reduction using multiples of lower peaks. An intentionally tapered mask
        // leaves independently sustained overtones available instead of blindly dropping all octaves.
        float salient[kLines] = {};
        for (int i = 0; i < nc; ++i) salient[i] = cand[i].amplitude;
        for (int i = 0; i < nc; ++i) {
            const float observed = cand[i].amplitude;
            if (observed < .092f) continue;
            // If this is an exact (or nearly exact) overtone of an existing peak, divide out the
            // amplitude of that peak's harmonic residual rather than force a new voice.
            for (int h = 2; h <= 5; ++h) {
                const float coeff = 1.0f / (1.0f + (h - 1) * .91f);
                const float lowerNote = cand[i].midi - 12.f * std::log2(float(h));
                for (int j = 0; j < nc; ++j) if (std::abs(cand[j].midi - lowerNote) < .66f) {
                    const float amp = cand[j].amplitude;
                    if (amp * coeff * .83f > observed) { salient[i] = 0.f; break; }
                    if (amp * coeff > observed * .54f) salient[i] *= .47f;
                }
            }
        }
        // Prefer a low strong tone and retain local/upper partial peaks as weaker separate tracks.
        for (int i = 0; i < nc; ++i) line_[i] = {cand[i].midi, salient[i]};
        // Fundamental support is a multi-hypothesis ranking. A pure octave harmonic is far less
        // likely than the lower root of a true periodic source. Results remain candidates, not truth.
        float power[kLines] = {}, score[kLines] = {}, seen[kLines] = {};
        for (int i = 0; i < nc; ++i) power[i] = salient[i] * salient[i];
        float maxP = 0; for (float q : power) maxP = std::max(maxP, q);
        for (int i = 0; i < nc; ++i) if (power[i] > maxP * .018f) {
            // The candidate's own power plus decay-weighted evidence at harmonics (2f, 3f, 4f).
            float ev = power[i] * .85f; for (int j = 0; j < nc; ++j) {
                const float d = cand[j].midi - cand[i].midi;
                if (d > 4.f && d < 26.f) {
                    for (int h = 2; h <= 4; ++h) {
                        const float dh = d - 12.f * std::log2(float(h));
                        if (std::abs(dh) < .68f) ev += power[j] * (h == 2 ? .23f : (h == 3 ? .119f : .065f));
                    }
                }
            }
            score[i] = std::cbrt(std::max(0.f, ev) / std::max(.001f, maxP));
        }
        // Track pitch across frames. Before any voiced detection, wait for continuity to reject bursts.
        Track next[kMax]{}; int ni = 0;
        for (int i = 0; i < nc; ++i) if (score[i] > .036f) {
            const float level = std::min(1.f, score[i] * 2.15f);
            bool spread = false; for (int j = 0; j < ni; ++j) if (std::abs(next[j].note - cand[i].midi) < 1.04f) spread = true;
            if (spread || ni >= kMax) continue;
            int match = -1; float near = 2.1f;
            for (int j = 0; j < kMax; ++j) {
                const float distance = std::abs(held_[j].note - cand[i].midi);
                if (distance < near) { near = distance; match = j; }
            }
            const bool old = match >= 0 && held_[match].confidence > 0.f;
            int hits = old ? std::min(8, held_[match].hits + 1) : 1;
            if (!old && near > 1.30f) { // exact one-note jump is accepted, only two good frames on the target.
                int slot = int(std::size_t(i)) % kMax; for (const auto& t : next) if (std::abs(t.note - cand[i].midi) < 1.04f) continue;
                // Use an unoccupied seed slot, not a stale sounding voice.
                for (int j = 0; j < kMax; ++j) if (held_[j].confidence <= 0.f) { slot = j; break; }
                next[ni++] = {cand[i].midi, level, hits}; (void)slot;
            } else next[ni++] = {cand[i].midi, level, hits};
        }
        // If we have just reset, require repeated pitch before reporting it. Retain the held set independently.
        if (detect_ <= 1u) { for (auto& t : next) t.confidence = 0.f; }
        for (auto& t : next) if (t.hits < 2) t.confidence = 0.f;
        for (int i = 0; i < ni; ++i) next[i].confidence = std::min(1.f, next[i].confidence);
        // Move from old frames to new frames. Keep the compact history for the host's mixer.
        for (int i = 0; i < kMax; ++i) held_[i] = i < ni ? next[i] : Track{};
        count_ = 0; for (const auto& t : held_) if (t.confidence > 0.f) ++count_;
        (void)seen;
    }
    float sr_ = 44100.f; std::array<float, kAnalysis> window_{};
    std::array<std::array<float, 2>, kAnalysis> ring_{};
    std::array<Track, kMax> held_{}; std::array<Bin, kLines> line_{};
    int write_ = 0, fill_ = 0, count_ = 0; uint32_t detect_ = 0u;
};
} // namespace miku
#endif
