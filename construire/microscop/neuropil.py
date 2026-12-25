"""Sinapse reale din scoarța cerebrală umană, pentru scenele microscopului.

Sursa: H01, reconstrucția prin microscopie electronică a 1 mm³ din lobul temporal uman (Shapson-Coe și colab., Science 2024),
volumele publice gs://h01-release: segmentarea c3, sinapsele și imaginile. Fiecare bloc are 3,4 µm și este rotit cu fanta pe planul y = 0,
terminația în sus. Unitatea fișierelor: 1 = 50 nm, ca în js/microscop/sinapsa.js. Pozițiile din fișier sunt cele măsurate; lărgirea fantei se face în scenă.

    pip install cloud-volume scikit-image scipy fast-simplification pillow
    python3 construire/microscop/neuropil.py [nume ...]      scrie date/em/<nume>.bin, .json și .jpg
"""
import json, os, sys
import numpy as np, fast_simplification as fs
from scipy import ndimage as N
from skimage import measure
from cloudvolume import CloudVolume
from PIL import Image
B = 'https://storage.googleapis.com/h01-release/data/'; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../date/em')
# centrul sinapsei în voxeli de 8 × 8 × 33 nm, segmentul presinaptic, cel postsinaptic și direcția spre terminație
SINAPSE = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sinapse.json')))
S, R, VX = 20, 1700, np.array([16, 16, 33.])


def volum(p, mip, **k): return CloudVolume(B + p, mip=mip, use_https=True, progress=False, fill_missing=True, bounded=False, **k)


def suprafata(m, tinta):
    f = N.gaussian_filter(np.pad(m, 1).astype(np.float32), 1.1)
    if f.max() < .55: return None
    v, t, _, _ = measure.marching_cubes(f, .5); t = t[:, ::-1]
    if len(t) > tinta: v, t = fs.simplify(v.astype(np.float32), t.astype(np.int32), target_count=int(tinta))
    return (v - 1) * S / 50, t


def bloc(nume):
    d = SINAPSE[nume]; sus = np.array(d['sus'], float); sus /= np.linalg.norm(sus); c = np.array(d['centru'], float) / [2, 2, 1]
    t = np.array([1, 0, 0.]); t -= t @ sus * sus; t /= np.linalg.norm(t); M = np.stack([t, sus, np.cross(t, sus)]); n = R // S
    h = np.ceil(R * 1.75 / VX).astype(int); p0 = np.rint(c).astype(int) - h; a = np.asarray(volum('20210601/c3', 1)[tuple(slice(int(x), int(x + 2 * q)) for x, q in zip(p0, h))])[..., 0]
    G = np.stack(np.meshgrid(*[np.arange(-n, n + 1) * S] * 3, indexing='ij'), -1).astype(float); q = np.clip(np.rint(G @ M / VX + (c - p0)).astype(int), 0, np.array(a.shape) - 1); b = a[q[..., 0], q[..., 1], q[..., 2]]
    ox = np.indices(b.shape) - n; raza = np.sqrt((ox ** 2).sum(0)) * S; pre, post = b == d['pre'], b == d['post']
    # doar bucata care ține de sinapsă
    def leaga(m):
        L, k = N.label(m, np.ones((3, 3, 3))); i = np.argmin(np.where(m, raza, 1e9)); return L == L.flat[i]
    pre, post = leaga(pre), leaga(post); fig, piese = [], []
    def adauga(tip, m, tinta):
        s = suprafata(m, tinta)
        if s is None or len(s[1]) < 12: return
        v, t = s; fig.append((v - n * S / 50, t)); piese.append({'tip': tip, 'v': len(v), 't': len(t)})
    adauga('pre', pre, 14000); adauga('post', post, 14000)
    # vecinii: toate prelungirile din sferă, fiecare cu detaliul după mărime
    e = N.find_objects(N.rankdata if False else np.searchsorted(u := np.unique(b), b) + 1); vec = []
    for i, k in enumerate(u):
        if k in (0, d['pre'], d['post']): continue
        o = e[i]; m = (b[o] == k) & (raza[o] < R * .98); vol = m.sum()
        if vol > 900: vec.append((vol, k, o))
    vec.sort(key=lambda x: -x[0]); vec = vec[:110]; tot = sum(v[0] ** .67 for v in vec)
    for vol, k, o in vec:
        m = (b[o] == k) & (raza[o] < R * .98); s = suprafata(m, max(60, 46000 * vol ** .67 / tot))
        if s is None or len(s[1]) < 12: continue
        v, t = s; fig.append((v + np.array([x.start for x in o]) * S / 50 - n * S / 50, t)); piese.append({'tip': 'vecin', 'v': len(v), 't': len(t)})
    # locuri pentru vezicule: în terminație, la peste 30 nm de membrană, mai dese lângă zona activă
    D = N.distance_transform_edt(pre) * S; rng = np.random.default_rng(5); y = ox[1] * S; r = np.sqrt(ox[0] ** 2 + ox[2] ** 2) * S
    cand = np.argwhere((D > 34) & (y > 60)); w = np.exp(-np.linalg.norm((cand - n) * S * [1, .8, 1], axis=1) / 330); ord_ = np.argsort(-w * rng.random(len(cand)) ** .35)[:60000]; P = []
    # mitocondria: cel mai încăpător loc din terminație, în afara norului de vezicule
    loc = np.where((y > 330) & (raza < 1200), D, 0); im = np.unravel_index(loc.argmax(), loc.shape); mito = {'p': ((np.array(im) - n) * S / 50).round(2).tolist(), 'r': round(float(loc.max()) / 50, 2)}
    Q = np.empty((0, 3))
    for i in ord_:
        x = (cand[i] - n) * S / 50 + rng.random(3) * .2
        if len(Q) and np.linalg.norm(Q - x, axis=1).min() < .92: continue
        if np.linalg.norm(x - mito['p']) < mito['r'] * .95 + .3: continue
        Q = np.vstack([Q, x])
        if len(Q) >= 280: break
    # imaginea reală, în planul în care a fost făcută, prin centrul sinapsei
    im_v = volum('20210601/4nm_raw', 1); k = 208; cc = np.array(d['centru']); z = int(round(cc[2]))
    img = np.asarray(im_v[int(cc[0]) - k:int(cc[0]) + k, int(cc[1]) - k:int(cc[1]) + k, z:z + 1])[..., 0, 0]; Image.fromarray(img.T).resize((832, 832), Image.LANCZOS).save(f'{OUT}/{nume}.jpg', quality=82)
    # fișierul: poziții Int16 (0,002 unități), indici Uint16 pe piesă
    pz = b''.join(np.clip(np.rint(v * 500), -32767, 32767).astype('<i2').tobytes() for v, _ in fig); ix = b''.join(t.astype('<u2').tobytes() for _, t in fig)
    open(f'{OUT}/{nume}.bin', 'wb').write(pz + ix)
    json.dump({'sursa': 'H01 c3', 'centru': d['centru'], 'pre': str(d['pre']), 'post': str(d['post']), 'vezicule': Q.round(2).ravel().tolist(), 'mito': mito, 'planimg': {'x': M[:, 0].round(4).tolist(), 'y': M[:, 1].round(4).tolist(), 'l': k * 2 * 8 / 50}, 'piese': piese}, open(f'{OUT}/{nume}.json', 'w'), separators=(',', ':'))
    print(nume, len(piese), 'piese', sum(p['t'] for p in piese), 'triunghiuri', len(Q), 'vezicule', mito, 'pre µm³', round(pre.sum() * (S / 1000) ** 3, 3), os.path.getsize(f'{OUT}/{nume}.bin') // 1024, 'kB')


if __name__ == '__main__':
    for x in sys.argv[1:] or SINAPSE: bloc(x)
