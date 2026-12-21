"""Independent checks for rendered Miku-fy PCM; not a timbre-quality listening test."""
import sys, wave, math
import numpy as np


def load(path):
    with wave.open(path, 'rb') as w:
        assert w.getsampwidth() == 2 and w.getnchannels() in (1, 2), (w.getsampwidth(), w.getnchannels())
        rate, frames = w.getframerate(), w.getnframes()
        raw = np.frombuffer(w.readframes(frames), dtype='<i2').reshape(-1, w.getnchannels()).astype(np.float64) / 32768
    return raw, rate


def dominant(x, sr, floor=50, ceiling=5000):
    n = len(x)
    # Zero-padded windowed FFT for the dominant finite-span frequency estimate.
    n_fft = 1 << int(np.ceil(np.log2(n * 4)))
    amp = np.abs(np.fft.rfft((x - x.mean()) * np.hanning(n), n_fft))
    lo, hi = round(floor/sr*n_fft), round(min(ceiling, sr / 2.1)/sr*n_fft)
    spectrum = amp[lo:hi]; k = int(np.argmax(spectrum))
    # Main-lobe fit to the log of power in the independent analyser.
    if 0 < k < len(spectrum)-1:
        a,b,c = np.log(np.maximum(spectrum[k-1:k+2], 1e-20))
        denominator = a - 2*b + c
        correction = .5*(a-c)/denominator if denominator < -.00001 else 0.
        return (lo+k+np.clip(correction,-.5,.5))*sr/n_fft
    return (lo+k)*sr/n_fft


def main(path):
    pcm, sr = load(path)
    mono = pcm.mean(axis=1)
    print(path, 'seconds', len(pcm)/sr, 'peak', np.max(np.abs(pcm)), 'rms', np.sqrt(np.mean(pcm**2)))
    if not np.isfinite(pcm).all() or not pcm.any():
        print('  no usable audio signal')
        return
    for i in range(math.ceil(len(mono)/sr)):
        a = mono[i*sr:(i+1)*sr];print('  second',i,'rms',round(float(np.sqrt(np.mean(a*a))),6))
    if len(mono)>2*sr:
        a=mono[sr:2*sr];f=dominant(a,sr);print('  dominant first full second after 1s',f)
        for h in [1,2,3,4,5,6]:
            out=[]
            for ch in range(pcm.shape[1]):
                q=pcm[sr:2*sr,ch]; w=np.hanning(len(q)); t=np.arange(len(q))
                out.append(2*abs(np.sum(q*w*np.exp(-2j*np.pi*h*f*t/sr)))/np.sum(w))
            print('   harmonic',h,'dB below first' ,round(20*math.log10((max(out)+1e-12)/max(pcm[sr:2*sr].std(),1e-12)),2),'amplitude',round(max(out),5))


if __name__=='__main__':
    for path in sys.argv[1:]:main(path)
