import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import firwin, fftconvolve

Fs, BW, SF = 1e6, 20e3, 7
M    = 2**SF              # 128 chips
OSF  = int(Fs/BW)         # 50
N    = M*OSF              # 6400 échantillons / symbole
Tsym = M/BW               # 6.4 ms
fc   = [15e3, 40e3, 65e3, 90e3]

t    = np.arange(N)/Fs
base = np.exp(1j*2*np.pi*(-BW/2*t + BW/(2*Tsym)*t**2))   # chirp de base

weights = 2**np.arange(SF-1, -1, -1)

file = open('imageM.bmp', 'rb')
data = file.read()
bits = np.unpackbits(np.frombuffer(data, dtype=np.uint8))
file.close()

pad = (-len(bits)) % 28
bits = np.concatenate([bits, np.zeros(pad, dtype=np.uint8)])
bits_packed = bits.reshape(-1, 4, 7)

def css_mod(sym):
    """sym : (n,) entiers 0..127 -> (n*N,) complexe, bande de base"""
    idx = (np.arange(N)[None, :] + sym[:, None]*OSF) % N   # cyclic shift
    return base[idx].reshape(-1)

def tx(bits_packed):
    sym = bits_packed @ weights                  # (n, 4) symboles
    tt  = np.arange(sym.shape[0]*N)/Fs
    x = sum(css_mod(sym[:, k]) * np.exp(2j*np.pi*fc[k]*tt) for k in range(4))
    return x, sym

def channel(x, snr_db):
    if snr_db is None:                           # canal parfait
        return x
    sigma2 = 10**(-snr_db/10) * Fs/BW            # variance totale du bruit
    n = np.sqrt(sigma2/2)*(np.random.randn(len(x)) + 1j*np.random.randn(len(x)))
    return x + n

h = firwin(1001, 12.5e3, fs=Fs)                  # passe-bas ~BW/2 + marge
base_dec = base[::OSF]                           # chirp de réf. à 128 éch.

def css_demod(rx, k):
    tt = np.arange(len(rx))/Fs
    y = rx*np.exp(-2j*np.pi*fc[k]*tt)            # ramène la voie k en bande de base
    y = fftconvolve(y, h, mode='same')           # isole la voie (rejette les voisines)
    y = y[::OSF].reshape(-1, M)                  # décimation à fe = BW : 128 éch./symbole
    z = np.fft.fft(y*np.conj(base_dec), axis=1)  # dechirp + FFT
    plt.figure()
    plt.stem(np.abs(z[0]))                       # plot le 1er symbole uniquement
    return np.argmax(np.abs(z), axis=1)          # position du pic = symbole

def rx(r):
    return np.stack([css_demod(r, k) for k in range(4)], axis=1)   # (n, 4)

def symbols_to_bits(sym):
    return ((sym[..., None] >> np.arange(SF-1, -1, -1)) & 1).astype(np.uint8)  # (n,4,7)

x,sym = tx(bits_packed)
r = channel(x, -6)
sym_rx = rx(r)
b_rx = symbols_to_bits(sym_rx)
byte_rx = np.packbits(b_rx)

f = open('imageR.bmp', 'wb')
f.write(byte_rx)
f.close()

# Spectre sur tout le signal
f = np.fft.fftshift(np.fft.fftfreq(len(x), 1/Fs))
X = np.fft.fftshift(np.fft.fft(x))
R = np.fft.fftshift(np.fft.fft(r))
plt.figure()
plt.plot(f/1e3, 20*np.log10(np.abs(X)/len(x) + 1e-12))
plt.xlim(-20, 120); plt.xlabel("Fréquence (kHz)"); plt.ylabel("Magnitude (dB)")
plt.grid()

plt.figure()
plt.plot(f/1e3, 20*np.log10(np.abs(R)/len(x) + 1e-12))
plt.xlim(-20, 120); plt.xlabel("Fréquence (kHz)"); plt.ylabel("Magnitude (dB)")
plt.grid()

# Spectrogramme sur 4 symboles
plt.figure()
plt.specgram(x[:4*N], NFFT=512, Fs=Fs, noverlap=384, sides='twosided', cmap='viridis')
plt.ylim(0, 110e3)
plt.xlabel("Temps (s)"); plt.ylabel("Fréquence (Hz)")

plt.figure()
plt.specgram(r[:4*N], NFFT=512, Fs=Fs, noverlap=384, sides='twosided', cmap='viridis')
plt.ylim(0, 110e3)
plt.xlabel("Temps (s)"); plt.ylabel("Fréquence (Hz)")
plt.show()

