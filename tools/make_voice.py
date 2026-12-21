#!/usr/bin/env python3
"""Original procedural vowel-bank generator for Miku-fy. No recorded artists."""
from pathlib import Path
import sys
import struct
import array
import numpy as np

RATE = 44100.0
BASE_NOTE = 57
OPENING = {65: "あ", 70: "い", 73: "う", 75: "え", 77: "お", 79: "ん"}
TARGETS = {
    "あ": ((790, 1282, 2720, 3890), (0.004, 0.034, 0.052, 0.068), (1.00, .76, .37, .24)),
    "い": ((283, 2334, 3060, 4050), (.010, .030, .049, .067), (1.0, .53, .33, .21)),
    "う": ((299, 1300, 2600, 3500), (.004, .048, .069, .081), (1.0, .43, .29, .19)),
    "え": ((430, 2140, 2860, 3960), (.006, .028, .045, .064), (1.0, .71, .40, .22)),
    "お": ((436, 896, 2720, 3670), (.004, .031, .053, .071), (1.0, .60, .27, .17)),
    "ん": ((281, 1030, 2440, 3390), (.006, .038, .061, .077), (1.0, .48, .24, .15)),
}


def write_voice(outfile: Path, sampled: np.ndarray):
    assert sampled.shape[0] == 4 and sampled.ndim == 3
    pcm = np.ascontiguousarray(np.asarray(np.rint(np.clip(sampled, -0.86, 0.86) * 32767.0), dtype="<i2").transpose(0, 2, 1))
    # One interleaved 4-channel 16-bit word per frame. The host reads standard WAVE_FORMAT_PCM.
    data = pcm.tobytes()
    header = struct.pack('<4sI4s4sIHHIIHH4sI', b'RIFF', 36 + len(data), b'WAVE', b'fmt ', 16, 1, 4, int(RATE),
                         int(RATE) * 8, 8, 16, b'data', len(data))
    outfile.write_bytes(header + data)


def main():
    from scipy import signal
    out = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "Content" / "Voice")
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0x6E696B75)
    banklen, tail = 8192, 1024
    noise = rng.standard_normal(banklen)
    noise = signal.sosfilt(signal.butter(2, 8800, "lp", fs=RATE, output="sos"), noise)
    noise /= np.std(noise)
    notes = np.arange(BASE_NOTE, 23, -1)
    print("Notes", notes[0], notes[-1], "levels", len(notes), flush=True)
    for i, (root, vowel) in enumerate(OPENING.items(), 1):
        print("bank",i,"first integer frame",flush=True)
        f0 = 440.0 * 2.0 ** ((root - 69) / 12)
        formants, onset, gains = TARGETS[vowel]
        bank = np.zeros((4, banklen), np.float32)
        bank_view = bank.tolist(); bank_view = [list(row) for row in bank_view]
        for level, base in enumerate(notes):
            pitch = 440.0 * 2.0 ** ((base - 69) / 12)
            n = banklen + tail + 512
            phase = np.arange(n, dtype=np.float64) * (pitch / RATE)
            tr = np.sin(2 * np.pi * phase)
            # Chest-voice seed + derivative-like breath and onset noise. F0 is base, same in every formant.
            seed = signal.sosfiltfilt(signal.butter(2, min(5300, 3.9 * pitch), "lp", fs=RATE, output="sos"),
                                      tr + .34 * tr**2 + .23 * tr**3 + .10 * tr**4)
            seed = .90 * seed + .11 * noise[np.arange(n) % banklen] * (1 + .14 * tr)
            seed += .044 * np.sin(2 * np.pi * 2.75 * phase) * np.exp(-phase * .33)
            seed += .010 * np.sin(2 * np.pi * 3.06 * phase) * np.exp(-phase * .26)
            aspiration = signal.sosfilt(signal.butter(2, [5200, 7600], "bp", fs=RATE, output="sos"),
                                        rng.standard_normal(n))
            seed += .14 * aspiration * np.exp(-np.arange(n) / (RATE * .019))
            t = np.arange(n) / RATE
            for k, (cf, dt, gain) in enumerate(zip(formants, onset, gains)):
                aperture = np.clip((t - dt + .008) / .036, 0, 1)
                aperture = aperture * aperture * (3 - 2 * aperture)
                b, a = signal.iirpeak(min(cf, 18500), 11 if k == 0 else 13, fs=RATE)
                wave = signal.lfilter(b, a, seed)
                wave = np.asarray(wave, dtype=np.float64) * np.asarray(aperture, dtype=np.float64) * float(gain) * (.60 if k in (2, 3) else 1)
                loop = np.asarray(wave[:int(banklen)], dtype=np.float64).copy()
                ramp = np.arange(int(tail), dtype=np.float64)
                rise = np.sin(ramp * (np.pi / 2 / float(tail))) ** 2
                if loop.shape != (banklen,): raise RuntimeError(('WAV NOT WRITTEN', 'wave', wave.shape, 'loop', loop.shape, 'rise', rise.shape, 'k', k, 'level', level))
                loop[-tail:] = loop[-tail:] * (1 - rise) + wave[banklen:banklen + tail] * rise
                bank_view[k][level] = array.array('f', loop.tolist())
            mean = sum(q for k in range(4) for q in bank_view[k][level]) / float(4 * banklen)
            for k in range(4):
                bank_view[k][level] = array.array('f', [q - mean for q in bank_view[k][level]])
        for k in range(4):
            for level in range(len(notes)):
                if len(bank_view[k][level]) != banklen: raise RuntimeError("Bank buffer length mismatch")
        print(f"{i:02} slot f0 {f0:.2f} Hz: ready to write", flush=True)
        packed = b"".join(bank_view[k][v].tobytes() for k in range(4) for v in range(len(notes)))
        write_voice(out / f"vowel_{i:02}.wav", np.frombuffer(packed, dtype="<f4").reshape(4, len(notes), banklen))
    (out / "ASSETS.txt").write_text(
        "Miku-fy original voice source banks. MIT; generated by tools/make_voice.py with NumPy/SciPy.\n"
        "No artist recording, brand samples, licensed voice model or MPC firmware content.\n"
        "34 pitch levels for MIDI 24..57, four formant responses per bank; the host resamples to the tracked pitch.\n"
        "Slots: 01 a, 02 i, 03 u, 04 e, 05 o, 06 n (closed-vowel transition, not a full final consonant).\n",
        encoding="utf-8")
    print(f"Done: {len(OPENING)} voices, {len(notes)} mip levels", flush=True)


if __name__ == "__main__":
    main()
