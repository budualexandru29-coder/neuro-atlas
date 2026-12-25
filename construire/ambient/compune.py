"""Compune muzica ambientală a atlasului: sinteză proprie, fără mostre și fără înregistrări străine.

Folosire: python3 compune.py <folder-de-lucru> <folder-site: date/ambient>
Scrie muzica.ogg (Opus), muzica.mp3 și partitura.json. Partitura conține intensitatea fiecărui strat, măsurată
din sunetul rezultat, și momentul fiecărui clopot; js/ambient.js mișcă galaxia după ea.

Piesa are 16 acorduri a câte 30 s. Fișierul este mai lung decât piesa: coada ultimului acord se suprapune
peste începutul reluării, deci bucla nu se aude.
"""
import base64, json, subprocess, sys
import numpy as np
from scipy.signal import oaconvolve, butter, sosfilt, sosfiltfilt
import pyloudnorm

SR, ACORD, COADA = 48000, 30.0, 22.0
rng = np.random.default_rng(1791)          # același fișier la fiecare rulare
TON = -3                                   # toată piesa stă cu trei semitonuri sub notele scrise mai jos
hz = lambda m: 440.0 * 2 ** ((m + TON - 69) / 12)

# (bas, note susținute, note înalte pentru voce și clopote, nuanța galaxiei 0..1)
# Drumul: re minor, coborâre pe terțe către tonalități tot mai îndepărtate, apoi întoarcere acasă.
ACORDURI = [
    ((38, 45), (50, 57, 60, 65, 76), (74, 76, 81, 84), .10),   # Dm9
    ((34, 41), (50, 57, 62, 65, 76), (74, 77, 81, 88), .22),   # Bbmaj7#11
    ((31, 43), (50, 58, 62, 65, 69), (74, 77, 79, 82), .16),   # Gm9
    ((39, 46), (50, 55, 58, 65, 69), (74, 77, 79, 81), .34),   # Ebmaj7#11
    ((36, 43), (51, 58, 62, 67, 74), (74, 75, 79, 82), .28),   # Cm9
    ((32, 44), (51, 60, 62, 67, 70), (72, 74, 79, 82), .46),   # Abmaj9#11
    ((29, 41), (51, 56, 60, 67, 72), (72, 75, 79, 84), .40),   # Fm9
    ((37, 44), (53, 56, 60, 67, 75), (72, 75, 79, 80), .58),   # Dbmaj9#11
    ((30, 42), (53, 58, 61, 68, 72), (73, 77, 80, 84), .72),   # Gbmaj9#11
    ((39, 46), (54, 58, 61, 65, 70), (73, 77, 78, 82), .84),   # Ebm9
    ((35, 42), (54, 58, 63, 65, 73), (73, 75, 78, 82), .95),   # Bmaj9#11
    ((32, 44), (54, 59, 63, 66, 70), (75, 78, 82, 83), .80),   # G#m9
    ((28, 40), (56, 59, 63, 66, 70), (75, 78, 80, 83), .66),   # Emaj9#11
    ((37, 44), (56, 59, 64, 71, 75), (76, 78, 80, 83), .50),   # C#m9
    ((33, 45), (56, 61, 64, 71, 73), (76, 80, 81, 85), .32),   # Amaj9
    ((33, 45), (57, 62, 64, 67, 71), (74, 76, 79, 81), .18),   # A7sus: rămâne deschis și cere începutul
]
# arcul piesei: cât de prezente sunt basul și armonia la fiecare acord; la al șaselea și al paisprezecelea basul aproape dispare și rămâne golul
BAS = (.8, .95, 1, 1, .85, .22, .9, 1, 1.12, .95, 1.1, .9, .75, .18, .85, .8)
ARM = (.62, .8, .9, 1, .85, .5, .85, 1, 1.15, 1.05, 1.2, 1, .75, .45, .85, .75)
L = len(ACORDURI) * ACORD
N = int((L + COADA) * SR)
gol = lambda: np.zeros((N, 2), np.float32)


def tabel(f0, amp, banda, lung=20, scara=1.0, mono=False):
    """PADsynth (Paul Nasca): fiecare armonică este un nor îngust de frecvențe cu faze la întâmplare."""
    n = 1 << lung; A = np.zeros(n // 2 + 1)
    for k, a in enumerate(amp, 1):
        f = f0 * k
        if a <= 0 or f > 15000: continue
        s = max((2 ** (banda / 1200) - 1) * f0 * k ** scara / 2, SR / n) * n / SR; c = f * n / SR
        i = np.arange(max(1, int(c - 4 * s)), min(n // 2, int(c + 4 * s) + 2)); A[i] += a / np.sqrt(s) * np.exp(-.5 * ((i - c) / s) ** 2)
    def canal():
        x = np.fft.irfft(A * np.exp(2j * np.pi * rng.random(A.size)), n); return x / np.sqrt(np.mean(x ** 2))
    l = canal(); return np.stack([l, l if mono else canal()], 1).astype(np.float32)


def bucata(t, n):
    return np.take(t, np.arange(n) + rng.integers(len(t)), axis=0, mode='wrap')


def anv(n, urca, coboara):
    """Anvelopă fără colțuri: urcă și coboară pe sinus pătrat."""
    e = np.ones(n, np.float32); a, r = int(urca * SR), int(coboara * SR)
    e[:a] = np.sin(np.linspace(0, np.pi / 2, a)) ** 2; e[-r:] *= np.cos(np.linspace(0, np.pi / 2, r)) ** 2; return e


def pune(d, t, x, g=1.0, pan=0.0):
    i = int(t * SR); m = min(len(x), N - i)
    if m <= 0: return
    u = (pan + 1) * np.pi / 4; d[i:i + m] += x[:m] * np.array([np.cos(u), np.sin(u)], np.float32) * np.float32(g * 1.414)


def lent(per, faza, a, b):
    """Modulație lentă; perioadele nu se împart una la alta, deci combinația nu se repetă vizibil."""
    t = np.arange(N) / SR; return (a + (b - a) * (.5 + .5 * np.sin(2 * np.pi * (t / per + faza)))).astype(np.float32)


def sala(t60=9.5, pre=.045):
    """Răspunsul unei săli uriașe: zgomot care se stinge, mai repede la înalte decât la joase."""
    n = int(t60 * 1.15 * SR); t = np.arange(n) / SR; ir = np.zeros((n, 2))
    for a, b, d in ((90, 350, 1.0), (350, 1400, .86), (1400, 4200, .58), (4200, 11000, .3)):
        z = sosfilt(butter(2, (a, b), 'band', fs=SR, output='sos'), rng.standard_normal((n, 2)), axis=0); ir += z * (10 ** (-3 * t / (t60 * d)))[:, None] * (.75 if a > 1000 else 1)
    ir *= (1 - np.exp(-t / .06))[:, None]; ir = np.vstack([np.zeros((int(pre * SR), 2)), ir]); return (ir / np.sqrt((ir ** 2).sum(0))).astype(np.float32)


IR = sala()
def cu_sala(x, uscat, ud):
    return x * np.float32(uscat) + (oaconvolve(x, IR, axes=0)[:N] * ud).astype(np.float32)
def banda(x, jos=None, sus=None, o=2):
    if jos: x = sosfilt(butter(o, jos, 'high', fs=SR, output='sos'), x, axis=0)
    if sus: x = sosfilt(butter(o, sus, 'low', fs=SR, output='sos'), x, axis=0)
    return x.astype(np.float32)


def adanc():
    """Basul: fundamentala abia bate, iar armonicele o fac auzită și în difuzorul telefonului."""
    x = gol()
    for i, (bas, *_) in enumerate(ACORDURI):
        n = int((ACORD + 13) * SR); e = anv(n, 11, 14)[:, None]
        for k, m in enumerate(bas):
            f = hz(m); jos = f < 42
            t = tabel(f * (2 if jos else 1), [1, .5, .3, .16, .1, .06, .035, .02], 9, mono=True)
            pune(x, i * ACORD, bucata(t, n) * e, (.62 if k == 0 else .34) * BAS[i])
            if jos: pune(x, i * ACORD, bucata(tabel(f, [1, .25], 6, mono=True), n) * e, .34 * BAS[i])
    return cu_sala(x * lent(23.7, .1, .72, 1)[:, None], .8, .16)


def pad():
    """Corpul armoniei: o variantă întunecată și una luminoasă, care se amestecă lent."""
    x, y = gol(), gol()
    intuneric = [1 / k ** 2.1 for k in range(1, 20)]; lumina = [(1 / k ** 1.25) * (1 if k % 2 else .7) for k in range(1, 34)]
    for i, (_, note, _, _) in enumerate(ACORDURI):
        for k, m in enumerate(note):
            d = rng.uniform(0, 3.5); n = int((ACORD + 11) * SR - d * SR); e = anv(n, rng.uniform(8, 11), rng.uniform(11, 14))[:, None]; f = hz(m); g = .30 * (58 / m) ** 4 * ARM[i]
            pune(x, i * ACORD + d, bucata(tabel(f, intuneric, 26), n) * e, g, rng.uniform(-.35, .35)); pune(y, i * ACORD + d, bucata(tabel(f, lumina, 34), n) * e, g * .55, rng.uniform(-.5, .5))
    y = banda(y, 200, 1300); a = lent(41.3, .6, .12, 1) * lent(17.9, .2, .7, 1); return cu_sala(banda(x, 75, 1500) * lent(29.1, 0, .8, 1)[:, None] + y * a[:, None], .45, .62)


def voce():
    """Un cor îndepărtat: aceeași sinteză, cu formanți de vocală închisă, note lungi care vin și pleacă."""
    x = gol(); formanti = ((320, 90, 1), (640, 110, .35), (2200, 200, .015))
    for i, (_, _, sus, _) in enumerate(ACORDURI):
        if i in (0, 5): continue                     # locuri de respiro
        for t, m, dur in ((6 + rng.uniform(0, 2), sus[(i * 2 + 1) % 4] - 12, 15), (17 + rng.uniform(0, 2), sus[(i + 2) % 4] - 12, 16)):
            f = hz(m); amp = [sum(g * np.exp(-.5 * ((f * k - c) / (b * 1.6)) ** 2) for c, b, g in formanti) + .05 / k ** 1.5 for k in range(1, 26)]
            n = int(dur * SR); pune(x, i * ACORD + t, bucata(tabel(f, amp, 38), n) * anv(n, 6, 8)[:, None], .24, rng.uniform(-.55, .55))
    return cu_sala(banda(x, 130, 1800), .16, .85)


def clopote():
    """Stele: clopote de sticlă rare. Fiecare lovitură ajunge în partitură, ca să aprindă o stea."""
    x, ev = gol(), []
    def lovitura(t, m, v, pan):
        f = hz(m); d = 5.5 * (72 / m) ** 2.2; n = int(d * 1.5 * SR); s = np.arange(n) / SR; y = np.zeros(n)
        for r, a, q in ((1, 1, 1), (1.0021, .55, .9), (2.003, .30, .55), (2.756, .10, .3), (4.07, .02, .2)):
            if f * r < 12000: y += a * np.sin(2 * np.pi * f * r * s + rng.uniform(0, 6.28)) * 10 ** (-3 * s / (d * q))
        y *= np.sin(np.minimum(1, s / .045) * np.pi / 2) ** 2; r = int(.05 * SR); y[-r:] *= np.linspace(1, 0, r)
        pune(x, t, np.repeat(y[:, None], 2, 1).astype(np.float32), .1 * v, pan); ev.append([round(t, 3), m, round(float(v), 2), round(float(pan), 2)])
    for i, (_, _, sus, _) in enumerate(ACORDURI):
        t0 = i * ACORD; dens = (3, 4, 4, 5, 5, 4, 5, 6, 7, 7, 7, 6, 5, 5, 4, 3)[i]
        t = t0 + 4.5 + rng.uniform(0, 1.5); p = rng.uniform(-.7, .7)       # un mic motiv după fiecare schimbare de acord
        for k, q in enumerate(rng.permutation(4)[:3 + i % 2]): lovitura(t, sus[q] - (12 if k != 1 else 0), .85 - .14 * k, p * (1 - .5 * k)); t += rng.uniform(.75, 1.5)
        for _ in range(dens): lovitura(t0 + rng.uniform(11, 29.5), int(sus[rng.integers(4)]) - (12 if rng.random() < .8 else 0), rng.uniform(.22, .62), rng.uniform(-.95, .95))
    e = gol(); d = int(.61 * SR); g = .42                                  # ecou care trece dintr-o parte în alta
    e[d:] += x[:-d, ::-1] * g; e[2 * d:] += x[:-2 * d] * g ** 2; e[3 * d:] += x[:-3 * d, ::-1] * g ** 3
    ev.sort(); return cu_sala(banda(x + e, 160, 2600), .5, .6), ev


def vant():
    """Vântul solar: zgomot filtrat, cu două benzi care se deplasează independent."""
    z = rng.standard_normal((N, 2)).astype(np.float32); x = gol()
    for (a, b), (p, f) in zip(((190, 420), (420, 900), (900, 1900)), ((37, 0), (53, .3), (31, .55))):
        g = (190 / a) ** 1.1; x += banda(z, a, b) * (lent(p, f, 0, 1) ** 2 * lent(p * 1.37, f * .7, .3, 1) * g)[:, None]
    return cu_sala(x, .35, .4) * anv(N, 14, 18)[:, None]


def fluiere():
    """Fluierături magnetosferice: undele joase ale unui fulger ajung după cele înalte, cu întârzierea t = D / √f
    (legea lui Eckersley). D este ales între 60 și 95 s^½, ca la fluierăturile terestre reale; aici sunt coborâte cu două octave."""
    x, ev = gol(), []
    for i in (1, 3, 5, 6, 8, 10, 12, 14):
        t0, D, pan = i * ACORD + rng.uniform(19, 25), rng.uniform(60, 95), rng.uniform(-.8, .8); f0, f1 = 4200.0, 520.0
        a, b = D / np.sqrt(f0), D / np.sqrt(f1); s = np.arange(int((b - a) * SR)) / SR; f = (D / (s + a)) ** 2 / 4
        y = np.sin(2 * np.pi * np.cumsum(f) / SR + .5 * np.sin(2 * np.pi * 5.1 * s)) * np.clip(np.sin(np.pi * s / s[-1]), 0, 1) ** 1.6 * (f / f[-1]) ** -.35
        pune(x, t0, np.repeat(y[:, None], 2, 1).astype(np.float32), .1, pan); ev.append([round(t0, 2), round(float(s[-1]), 2), round(float(pan), 2)])
    return cu_sala(x, .06, .8), ev


def valuri():
    """Un val foarte jos la fiecare schimbare de acord."""
    x, ev = gol(), []
    for i, (bas, *_) in enumerate(ACORDURI):
        t0 = i * ACORD + 1.2; n = int(11 * SR); s = np.arange(n) / SR; f = hz(bas[1]) * (1 + .12 * np.exp(-s / .9)); ph = 2 * np.pi * np.cumsum(f) / SR
        y = (np.sin(ph) + .35 * np.sin(2 * ph) + .12 * np.sin(3 * ph)) * (1 - np.exp(-s / .7)) ** 2 * np.exp(-s / 2.6) * np.cos(np.linspace(0, np.pi / 2, n)) ** 2
        pune(x, t0, np.repeat(y[:, None], 2, 1).astype(np.float32), .5 * BAS[i] ** .5 if i else .3); ev.append(round(t0, 2))
    return cu_sala(banda(x, None, 900), .8, .3), ev


def main(lucru, site):
    st = {'adanc': adanc(), 'pad': pad(), 'voce': voce()}; st['clopote'], stele = clopote(); st['vant'] = vant(); st['fluiere'], semnale = fluiere(); st['valuri'], val = valuri()
    # nivelurile straturilor, în LUFS, măsurate pe strat
    for k, tinta in dict(adanc=-27.5, pad=-24, voce=-27.5, clopote=-30.5, vant=-37, fluiere=-42, valuri=-31).items():
        l = pyloudnorm.Meter(SR).integrated_loudness(st[k]); st[k] *= np.float32(10 ** ((tinta - l) / 20)); print(f'{k:8s} {l:6.1f} -> {tinta} LUFS, vârf {np.abs(st[k]).max():.3f}', flush=True)
    m = sum(st.values()); m = sosfiltfilt(butter(1, 30, 'high', fs=SR, output='sos'), m, axis=0)
    mij = sosfilt(butter(1, (210, 430), 'band', fs=SR, output='sos'), m, axis=0); m = m - .22 * mij; sus = sosfilt(butter(1, 1100, 'high', fs=SR, output='sos'), m, axis=0); m = m - .45 * sus     # mai puțină aglomerare sub voce
    m *= 10 ** ((-20 - pyloudnorm.Meter(SR).integrated_loudness(m)) / 20); v = np.abs(m).max(); print('vârf înainte de limitare', round(20 * np.log10(v), 1), 'dBFS')
    p = .6; a = np.abs(m); m = np.where(a > p, np.sign(m) * (p + (.8 - p) * np.tanh((a - p) / (.8 - p))), m).astype(np.float32)
    m.tofile(lucru + '/mix.f32'); [np.save(f'{lucru}/{k}.npy', x[::1]) for k, x in st.items()]
    intra = ['ffmpeg', '-y', '-v', 'error', '-f', 'f32le', '-ar', str(SR), '-ac', '2', '-i', lucru + '/mix.f32', '-map_metadata', '-1', '-metadata', 'title=Neuro Atlas: ambient']
    subprocess.run(intra + ['-c:a', 'libopus', '-b:a', '96k', '-vbr', 'on', site + '/muzica.ogg'], check=True); subprocess.run(intra + ['-c:a', 'libmp3lame', '-q:a', '5', site + '/muzica.mp3'], check=True)
    # partitura: 10 valori pe secundă pentru fiecare strat, din sunetul cu reverberație
    pas = SR // 10; cad = N // pas; straturi = {}
    for k in ('adanc', 'pad', 'voce', 'vant', 'clopote', 'valuri', 'fluiere'):
        r = np.sqrt((st[k][:cad * pas] ** 2).mean(1).reshape(cad, pas).mean(1)); a, b = np.percentile(r, 4), np.percentile(r, 99.5); straturi[k] = base64.b64encode((np.clip((r - a) / (b - a), 0, 1) * 255).astype(np.uint8).tobytes()).decode()
    json.dump(dict(durata=L, total=round(N / SR, 3), pe_secunda=10, acord=ACORD, nuante=[a[3] for a in ACORDURI], straturi=straturi, stele=stele, valuri=val, fluiere=semnale), open(site + '/partitura.json', 'w'), separators=(',', ':'))


if __name__ == '__main__': main(sys.argv[1], sys.argv[2])
