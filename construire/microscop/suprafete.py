"""Suprafața moleculară a structurilor din date/molecule, calculată din toți atomii fișierelor PDB orientate (OPM).

Intrare: același folder de fișiere PDB ca la molecule.py. Ieșire: date/molecule/supr/<id>.bin și date/molecule/supr/index.json.
Pentru fiecare lanț: densitate gaussiană a atomilor pe o rețea de 1,3 Å, izosuprafață (marching cubes), decimare.
Fișierul: pentru fiecare lanț, Int16 x, y, z (0,05 Å), numărul Cα celui mai apropiat, clasa restului (0 hidrofob, 1 polar, 2 bazic, 3 acid), apoi Uint16 triunghiuri.
<id>-sit.bin: peretele fin al buzunarului pentru fiecare ligand cu resturi măsurate (Int16 x, y, z, lanț, clasă), cu numerele în index la <id>-sit: [numele ligandului, vârfuri, triunghiuri].

  python construire/microscop/suprafete.py /tmp/pdb [k n]
"""
import json, os, sys
import numpy as np
import fast_simplification as fs
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes

IN = sys.argv[1]; MOL = os.path.join(os.path.dirname(__file__), '../../date/molecule'); OUT = MOL + '/supr'; H = 1.3
CLASA = {**{r: 1 for r in ('SER', 'THR', 'ASN', 'GLN', 'TYR', 'CYS', 'HIS', 'YCM')}, 'LYS': 2, 'ARG': 2, 'ASP': 3, 'GLU': 3}


def citeste(pid):
    L = {}
    for l in open(f'{IN}/{pid}.pdb', errors='ignore'):
        if l.startswith('ENDMDL'): break
        if l[:4] != 'ATOM' and not (l[:6] == 'HETATM' and l[17:20] in ('YCM', 'DAL', 'MEA')) or l[16] not in ' A1' or l[76:78].strip() in ('H', 'D') or l[12:16].strip()[:1] == 'H': continue
        L.setdefault(l[21], {}).setdefault(int(l[22:26]), [l[17:20].strip(), {}])[1].setdefault(l[12:16].strip(), (float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return L


def kabsch(A, B):
    a, b = A.mean(0), B.mean(0); U, S, V = np.linalg.svd((A - a).T @ (B - b)); D = np.diag([1, 1, np.sign(np.linalg.det(V.T @ U.T))]); R = V.T @ D @ U.T; return R, b - R @ a


def suprafata(P, tinta, H=H, sig=1.75, niv=.42):
    lo = P.min(0) - 7; n = np.ceil((P.max(0) + 7 - lo) / H).astype(int); G = np.zeros(n, np.float32); f = (P - lo) / H; i = f.astype(int); f -= i
    for d in np.ndindex(2, 2, 2): np.add.at(G, tuple((i + d).T), np.prod(np.where(d, f, 1 - f), axis=1))
    s = sig / H; G = gaussian_filter(G, s); V, F, _, _ = marching_cubes(G, niv / ((2 * np.pi) ** 1.5 * s ** 3)); V = V * H + lo
    V, F = fs.simplify(V.astype(np.float32), F.astype(np.int32), target_count=min(tinta, len(F) - 1), agg=4); u = np.unique(F); m = np.full(len(V), -1); m[u] = np.arange(len(u)); return V[u], m[F]


os.makedirs(OUT, exist_ok=True); ids = sorted(f[:-5] for f in os.listdir(MOL) if f.endswith('.json') and f != 'index.json'); k, n = (int(a) for a in sys.argv[2:4]) if len(sys.argv) > 3 else (0, 1); idx = {}
for mid in ids[k::n]:
    M = json.load(open(f'{MOL}/{mid}.json')); A = citeste(M['pdb'].lower()); X, Y = [], []
    for l in M['lanturi']:
        for j, nr in enumerate(l['nr']):
            r = A.get(l['l'], {}).get(nr)
            if r and 'CA' in r[1]: X.append(r[1]['CA']); Y.append(np.array(l['ca'][3 * j:3 * j + 3]) / 10)
    X, Y = np.array(X), np.array(Y); R, t = kabsch(X, Y); ab = np.sqrt((((X @ R.T + t) - Y) ** 2).sum(1).mean()); assert ab < .2, (mid, ab)
    tot = sum(len(l['nr']) for l in M['lanturi']); T = np.clip(tot * 9, 6000, 18000); b, e = b'', []
    for l in M['lanturi']:
        P, C, K = [], [], []
        for j, nr in enumerate(l['nr']):
            r = A[l['l']].get(nr)
            if r: P += r[1].values(); C += [CLASA.get(r[0], 0)] * len(r[1]); K += [j] * len(r[1])
        P = np.array(P) @ R.T + t; V, F = suprafata(P, int(T * len(l['nr']) / tot) + 200); _, i = cKDTree(P).query(V); b += np.c_[V * 20, np.array(K)[i], np.array(C)[i]].round().astype('<i2').tobytes() + F.astype('<u2').tobytes(); b += b'\0' * (len(b) % 4); e.append([len(V), len(F)]); assert len(V) < 65536
    open(f'{OUT}/{mid}.bin', 'wb').write(b); idx[mid] = e
    # buzunarele
    P, C, K = [], [], []
    for a, l in enumerate(M['lanturi']):
        if l['rol'] == 'peptid': continue
        for nr in l['nr']:
            r = A[l['l']].get(nr)
            if r: P += r[1].values(); C += [CLASA.get(r[0], 0)] * len(r[1]); K += [a] * len(r[1])
    P = np.array(P) @ R.T + t; C, K = np.array(C), np.array(K); b, e, vaz = b'', [], set()
    for g in M['liganzi']:
        if g.get('ion') or not g['contacte'] or g['nume'] in vaz: continue
        vaz.add(g['nume']); q = np.array([a[1:4] for a in g['at']]) / 10; ap = P[cKDTree(q).query(P)[0] < 17]; V, F = suprafata(ap, 10 ** 9, .8, 1.15, .4); d = cKDTree(q).query(V)[0]; F = F[(d[F] < 9.5).all(1)]
        V, F = fs.simplify(V.astype(np.float32), F.astype(np.int32), target_count=min(5200, len(F) - 1), agg=3) if len(F) > 5200 else (V, F); u = np.unique(F); m = np.full(len(V), -1); m[u] = np.arange(len(u)); V, F = V[u], m[F]; _, i = cKDTree(P).query(V)
        b += np.c_[V * 20, K[i], C[i]].round().astype('<i2').tobytes() + F.astype('<u2').tobytes(); b += b'\0' * (len(b) % 4); e.append([g['nume'], len(V), len(F)])
    if e: open(f'{OUT}/{mid}-sit.bin', 'wb').write(b); idx[mid + '-sit'] = e
json.dump(idx, open(f'{OUT}/_{k}.json', 'w'))
if n == 1 or len([f for f in os.listdir(OUT) if f.startswith('_')]) == n:
    I = {}; [I.update(json.load(open(f'{OUT}/{f}'))) for f in os.listdir(OUT) if f.startswith('_')]; [os.remove(f'{OUT}/{f}') for f in os.listdir(OUT) if f.startswith('_')]; json.dump(dict(sorted(I.items())), open(f'{OUT}/index.json', 'w'), separators=(',', ':')); print(len(I))
