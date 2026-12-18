import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import firwin, fftconvolve

Fs, BW, SF = 1e6, 20e3, 7
M    = 2**SF              # 128 chips
OSF  = int(Fs/BW)         # 50
N    = M*OSF              # 6400 échantillons / symbole
Tsym = M/BW               # 6.4 ms
fc   = [15e3, 40e3, 65e3, 90e3]
NUP, NDOWN = 8, 2                      # 8 chirps montants, 2 descendants (comme LoRa)

t    = np.arange(N)/Fs
base = np.exp(1j*2*np.pi*(-BW/2*t + BW/(2*Tsym)*t**2))   # chirp de base

h = firwin(1001, 12.5e3, fs=Fs)                  # passe-bas ~BW/2 + marge
base_dec = base[::OSF]                           # chirp de réf. à 128 éch.

weights = 2**np.arange(SF-1, -1, -1)

file = open('imageM.bmp', 'rb')
data = file.read()
bits = np.unpackbits(np.frombuffer(data, dtype=np.uint8))
file.close()

pad = (-len(bits)) % 28
bits = np.concatenate([bits, np.zeros(pad, dtype=np.uint8)])
bits_packed = bits.reshape(-1, 4, 7)

def preamble():
    chirps = np.concatenate([np.tile(base, NUP)])#, np.tile(np.conj(base), NDOWN)])
    tt = np.arange(len(chirps))/Fs
    return chirps*np.exp(2j*np.pi*fc[0]*tt)
    return sum(chirps*np.exp(2j*np.pi*f*tt) for f in fc)   # même préambule sur les 4 voies

def css_mod(sym):
    """sym : (n,) entiers 0..127 -> (n*N,) complexe, bande de base"""
    idx = (np.arange(N)[None, :] + sym[:, None]*OSF) % N   # cyclic shift
    return base[idx].reshape(-1)

def tx(bits_packed):
    sym = bits_packed @ weights                  # (n, 4) symboles
    tt  = np.arange(sym.shape[0]*N)/Fs
    x = sum(css_mod(sym[:, k]) * np.exp(2j*np.pi*fc[k]*tt) for k in range(4))
    return x, sym

def channel(x, snr_db, delay=None):
    if delay is None:
        delay = np.random.randint(0, 6400)
    if snr_db is None:                           # canal parfait
        return np.concatenate([np.zeros(delay, complex), x]), delay
    x = np.concatenate([np.zeros(delay, complex), x])
    sigma2 = 10**(-snr_db/10) * Fs/BW            # variance totale du bruit
    n = np.sqrt(sigma2/2)*(np.random.randn(len(x)) + 1j*np.random.randn(len(x)))
    return x + n, delay

def detect(r):
    chirps = np.concatenate([np.tile(np.conj(base), NUP)])#, np.tile(base, NDOWN)])
    tt = np.arange(len(chirps))/Fs
    # invPreamble = sum(chirps*np.exp(2j*np.pi*f*tt) for f in fc)

    invPreamble = chirps*np.exp(-2j*np.pi*fc[0]*tt)
    a = r[:len(invPreamble)] * invPreamble


    # Fe/BW * (N/2 -imax)
    L = len(a)
    b = np.abs(np.fft.fft(a))
    i = np.argmax(b)
    if i > L//2:
        i -= L                          # indice signé : -256
    fpic = i*Fs/L
    tau = int(-fpic*N/BW) % N

    return tau, b[tau]/np.median(b), b           # rapport pic / plancher = critère de détection

def css_demod(rx, k):
    nsym = len(rx) // N                          # symboles complets disponibles
    rx = rx[:nsym*N] 
    tt = np.arange(len(rx))/Fs
    y = rx*np.exp(-2j*np.pi*fc[k]*tt)            # ramène la voie k en bande de base
    y = fftconvolve(y, h, mode='same')           # isole la voie (rejette les voisines)
    y = y[::OSF].reshape(-1, M)                  # décimation à fe = BW : 128 éch./symbole
    z = np.fft.fft(y*np.conj(base_dec), axis=1)  # dechirp + FFT
    return np.argmax(np.abs(z), axis=1)          # position du pic = symbole

def rx(r):
    return np.stack([css_demod(r, k) for k in range(4)], axis=1)   # (n, 4)

def symbols_to_bits(sym):
    return ((sym[..., None] >> np.arange(SF-1, -1, -1)) & 1).astype(np.uint8)  # (n,4,7)


pre = preamble()
x,sym = tx(bits_packed)
r, delay = channel(np.concatenate([pre, x]), None, None)
tau, ratio, b = detect(r)
print("retard réel :", delay, " estimé :", tau, " ratio :", round(ratio, 1))

offset = tau+len(pre)
sym_rx = rx(r[offset:])
b_rx = symbols_to_bits(sym_rx)
byte_rx = np.packbits(b_rx)

f = open('imageR.bmp', 'wb')
f.write(byte_rx)
f.close()

# Spectre sur tout le signal
f = np.fft.fftshift(np.fft.fftfreq(len(x), 1/Fs))
f2 = np.fft.fftshift(np.fft.fftfreq(len(r)-offset, 1/Fs))
X = np.fft.fftshift(np.fft.fft(x))
R = np.fft.fftshift(np.fft.fft(r[offset:]))
plt.figure()
plt.plot(f/1e3, 20*np.log10(np.abs(X)/len(x) + 1e-12))
plt.xlim(-20, 120); plt.xlabel("Fréquence (kHz)"); plt.ylabel("Magnitude (dB)")
plt.grid()

plt.figure()
plt.plot(f2/1e3, 20*np.log10(np.abs(R)/(len(r)-offset) + 1e-12))
plt.xlim(-20, 120); plt.xlabel("Fréquence (kHz)"); plt.ylabel("Magnitude (dB)")
plt.grid()

k = 0                                                   # voie observée
seg = r[tau : tau + len(pre)]
tt  = np.arange(len(seg))/Fs
y = seg*np.exp(-2j*np.pi*fc[k]*tt)
y = fftconvolve(y, h, mode='same')[::OSF].reshape(-1, M)      # (10, 128)

Z_up   = np.fft.fft(y[:NUP]*np.conj(base_dec), axis=1)        # chirps montants
Z_down = np.fft.fft(y[NUP:]*base_dec,          axis=1)        # chirps descendants

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for z in Z_up:   ax[0].plot(20*np.log10(np.abs(z)))
for z in Z_down: ax[1].plot(20*np.log10(np.abs(z)))
ax[0].set_title("Montants : pic à la case 0"); ax[1].set_title("Descendants : pic à la case 0")
for a in ax: a.set_xlabel("Case FFT"); a.set_ylabel("dB")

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

