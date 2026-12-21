#!/usr/bin/env python3
"""Build the original, bundled, pitch-stable vowel source for Miku-fy.

This is a vocal-like physical model, NOT a sample or a clone of Hatsune Miku.
Comb glottal source + low-passed turbulence burst are shaped through a rising
vocal-tract aperture and parallel formants. A reversible bank of pitch levels
supports seamless source resampling/mipmapping. ん is a closed transition,
not a full final /N/.

Usage: python voices.py [OUTPUT_CONTENT_DIRECTORY]
Requires numpy. Generated wave data is released under MIT.
"""
from pathlib import Path
import sys
import numpy as np

SR = 44100
BASE_MIDI = 57  # A3, chosen to keep 4 kHz source below Nyquist when pitch is raised
FREQS = (440 * 2 ** ((np.arange(BASE_MIDI, 49, -1) - 69) / 12)).astype(np.float32)
SLOTS = {38: "あ", 53: "い", 61: "う", 65: "え", 69: "お", 72: "ん"}
# F1/F2/F3 Hz, F4 Hz, delays and levels in seconds and amplitude; all f5 < source Nyquist.
VOWELS = {
    "あ": ((790, 1282, 2720, 3890), (0.004, 0.034, 0.052, 0.068), (1.00, .76, .37, .24)),
    "い": ((283, 2334, 3060, 4050), (.010, .030, .049, .067), (1.0, .53, .33, .21)),
    "う": ((299, 1300, 2600, 3500), (.004, .048, .069, .081), (1.0, .43, .29, .19)),
    "え": ((430, 2140, 2860, 3960), (.006, .028, .045, .064), (1.0, .71, .40, .22)),
    "お": ((436, 896, 2720, 3670), (.004, .031, .053, .071), (1.0, .60, .27, .17)),
    "ん": ((281, 1030, 2440, 3390), (.006, .038, .061, .077), (1.0, .48, .24, .15)),
}
EXPECTED = {
    "あ": ("a", "open, bright syllable core"),
    "い": ("i", "lower F1, high second formant"),
    "う": ("u", "rounded, low formants"),
    "え": ("e", "between а and и"),
    "お": ("o", "rounded, first/second formants close"),
    "ん": ("n", "soft nasal-like closed vowel; no trailing consonant in this version"),
}


def save(name, x, channels):
    from scipy.io import wavfile
    import scipy
    peak = float(np.max(np.abs(x)))
    if peak > 0.94: raise ValueError(f'{name} unnormalized peak {peak}')
    with open(name, 'wb') as f:
        wavfile.write(f, SR, np.round(x.T * 32767).astype('<i2'))


def main():
    from wave import open as open_wav
    out = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / 'Content' / 'Voice')
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0x6E696B75)
    banklen = 8192
    tail = 1024  # crossfade into a seamless loop after opening the vowel

    def band_source(n, cutoff=None, low=None, high=None):
        x = rng.standard_normal(n) * np.sqrt(2.0)
        # Frequency-domain second-order Linkwitz-Riley slopes, zero-phase (bank only).
        f = np.fft.rfftfreq(n, 1 / SR)
        h = np.ones(len(f))
        if cutoff:
            h /= 1 + (f / cutoff) ** 4
        if low:
            h *= (f / low) ** 2 / (1 + (f / low) ** 2)
        if high:
            h /= 1 + (f / high) ** 4
        return np.fft.irfft(np.fft.rfft(x) * h, n)

    def formant(signal, cf, q):
        freq = np.fft.rfftfreq(len(signal), 1 / SR)
        response = 1 / (1 + 1j * q * (freq / cf - cf / np.maximum(freq, 1.0)))
        return np.fft.irfft(np.fft.rfft(signal) * response, len(signal))

    noise = rng.standard_normal(banklen)
    freqs = np.fft.rfftfreq(banklen, 1 / SR)
    noise = np.fft.irfft(np.fft.rfft(noise) / (1 + (freqs / 8800) ** 4), banklen)
    noise /= np.std(noise)
    noise = np.tile(noise, 16)
    lines = ["# Original voicebank for Miku Glide", "",
             "All waveforms are procedurally synthesized by `plugins/Miku Glide/tools/voices.py`.",
             "No recordings, no artist recordings, no samples obtained from MPC firmware.",
             "These assets are original formant speech-like sources, not the identity or",
             "voice of Hatsune Miku, nor a full Japanese speech/TTS engine.", "",
             "| Slot | Romanization | Design intent |", "|---|---|---|"]
    for i, (note, vowel) in enumerate(SLOTS.items(), 1):
        formants, times, gains = VOWELS[vowel]
        bank = np.zeros((4, banklen), np.float32)
        for voice, f0 in enumerate(FREQS):
            n = banklen + tail + 512
            ph = (np.arange(n) * (f0 / SR)).astype(np.float32)
            tr = np.sin(2 * np.pi * ph)
            # LF derivative-like soft pulse: a breathy chest-voice seed, with uneven harmonic tilt.
            glottis = 0.35 * tr + 0.46 * tr**2 + 0.29 * tr**3 + 0.13 * tr**4 + 0.06 * tr**5
            # Damping rises with pitch, so higher mip levels are less bright; preserve natural register.
            glottis = band_source(n, cutoff=min(5400, 3.9*f0))
            glottis = 0.90 * glottis + 0.10 * noise[:n] * (1 + 0.13 * tr)
            # Short, noisy consonant-like onset and little upper-band breath.
            onset_noise = band_source(n, low=5200, high=7600)
            onset = np.exp(-np.arange(n) / (SR * .019))
            glottis += .19 * onset_noise * onset
            # Two/three harmonics of pitch add a subtle periodic upper band on long notes.
            glottis += .046 * np.sin(2 * np.pi * 2.75 * ph) * np.exp(-ph * .4)
            glottis += .012 * np.sin(2 * np.pi * 3.06 * ph) * np.exp(-ph * .33)
            for k, (cf, dt, gain) in enumerate(zip(formants, times, gains)):
                phase = np.arange(n) / SR
                d = np.clip((phase - dt + .008) / .036, 0, 1)
                d = d * d * (3 - 2 * d)
                x = formant(glottis, min(cf, 18500), 13 if k == 0 else 15)
                wave = x * d * gain * (0.6 if k in (2, 3) else 1)
                loop = np.asarray(wave[:8192], dtype=np.float64).reshape(8192)
                rise = np.sin(np.radians(np.arange(1024) * 90.0 / 1024.0))**2
                loop[7168:8192] = loop[7168:8192] * (1 - rise) + wave[8192:9216] * rise
                bank[k, voice] = loop
            # Tiny DC correction from half-wave glottal shaping.
            bank[:, voice] -= bank[:, voice].mean()
        # Crossfade the release into the opening for a continuous source bank.
        # The host resamples each period proportionally, so root pitch stays exactly calibrated.
        peak = np.max(np.abs(bank))
        if peak > .97: bank *= .97 / peak
        save(out / f"vowel_{i:02d}.wav", bank, 4)
        lines.append(f"| {i:02d} — {vowel} ({note}, {FREQS[0]:.2f} Hz) | {EXPECTED[vowel][0]} | {EXPECTED[vowel][1]} |")
    (out / "ASSETS.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print(f"{len(SLOTS)} voiced F0 banks, {len(FREQS)} levels each, {banklen/SR:.3f} s looping bank; {out}")


if __name__ == "__main__":
    main()
