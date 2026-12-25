"""Suprafețe moleculare ușoare, pentru scenele în care aceeași proteină apare de zeci de ori (sinapsa).

Intrare: folderul cu fișiere PDB orientate (OPM), ca la molecule.py. Ieșire: date/molecule/miniaturi.json și miniaturi.bin.
Pentru fiecare proteină: toți atomii, densitate gaussiană, izosuprafață, decimare. y = perpendiculara pe membrană, exteriorul celulei în sus, 0 = mijlocul membranei.
Vârf: Int16 x, y, z (0,05 Å), umbra (0..1000, cât de îngropat este vârful între atomi), lanțul; apoi Uint16 triunghiuri.

  python construire/microscop/miniaturi.py /tmp/pdb
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
IN = sys.argv[1]; A0 = sys.argv; sys.argv = [A0[0], IN]
MOL = os.path.join(os.path.dirname(__file__), '../../date/molecule')
src = open(os.path.join(os.path.dirname(__file__), 'suprafete.py')).read().split("os.makedirs(OUT")[0]; exec(compile(src, 'suprafete', 'exec'))
# id: (id-ul din date/molecule sau codul PDB, triunghiuri, lanțurile păstrate sau None)
L = {'ampa': ('ampa', 1500, None), 'nmda': ('nmda-ketamina', 1500, None), 'gabaa': ('gabaa-diazepam', 1200, None), 'glicina': ('glicina-stricnina', 1200, None), 'nach': ('nach-nicotina', 1200, None), 'nachm': ('nach-muscular', 1200, None),
     'gpcr': ('d1', 1100, None), 'cav': ('cav22', 1600, None), 'eaat': ('eaat1', 1100, None), 'dat': ('dat-nortriptilina', 700, None), 'gat': ('gat1-tiagabina', 700, None), 'ache': ('ache-donepezil', 700, None),
     'vatp': ('6vq7', 520, None), 'snare': ('1sfc', 420, 'ABCD'), 'nrx': ('3b3q', 900, None)}
I, B = {}, b''
for k, (m, tri, lan) in L.items():
    f = f'{MOL}/{m}.json'
    if os.path.exists(f):
        M = json.load(open(f)); A = citeste(M['pdb'].lower()); X, Y = [], []
        for l in M['lanturi']:
            for j, nr in enumerate(l['nr']):
                r = A.get(l['l'], {}).get(nr)
                if r and 'CA' in r[1]: X.append(r[1]['CA']); Y.append(np.array(l['ca'][3 * j:3 * j + 3]) / 10)
        R, t = kabsch(np.array(X), np.array(Y)); ch = [l['l'] for l in M['lanturi'] if l['rol'] != 'peptid']; pdb = M['pdb']
    else: A = citeste(m); pdb = m.upper(); R, t = np.array([[1., 0, 0], [0, 0, 1], [0, -1, 0]]), np.zeros(3); ch = [c for c in A if not lan or c in lan]
    P, C = [], []
    for i, c in enumerate(ch):
        for r in A[c].values(): P += r[1].values(); C += [i] * len(r[1])
    P = np.array(P) @ R.T + t
    if not os.path.exists(f):
        c = P.mean(0)
        if m == '6vq7': c[1] = 0
        P = P - c
        if m in ('1sfc', '3b3q'): u, s, v = np.linalg.svd(P[::7], full_matrices=False); v = v if np.linalg.det(v) > 0 else v * [[1], [1], [-1]]; P = P @ (v.T if m == '1sfc' else v[[1, 0, 2]].T * [1, 1, -1])  # axa lungă: x la SNARE, y la neurexină
    V, F = suprafata(P, 10 ** 9, 2.8, 3.2, .42); F = F[:, ::-1]
    for ag in (3, 5, 7, 9):
        if len(F) > tri * 1.1: V, F = fs.simplify(V.astype(np.float32), F.astype(np.int32), target_count=tri, agg=ag)
    q = np.unique(F); w = np.full(len(V), -1); w[q] = np.arange(len(q)); V, F = V[q], w[F]; T = cKDTree(P); n = np.zeros_like(V); fn = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]); [np.add.at(n, F[:, q], fn) for q in range(3)]; n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-9
    n = np.nan_to_num(n); d = np.array([len(x) for x in T.query_ball_point(V + n * 8, 24)]); u = np.clip((d - np.percentile(d, 4)) / (np.percentile(d, 96) - np.percentile(d, 4)), 0, 1)
    B += np.c_[V * 20, u * 1000, np.array(C)[T.query(V)[1]]].round().astype('<i2').tobytes() + F.astype('<u2').tobytes(); B += b'\0' * (len(B) % 4)
    I[k] = dict(pdb=pdb, v=len(V), t=len(F)); print(k, pdb, len(V), len(F), V.min(0).round(), V.max(0).round(), 'sens', round(float((n * (V - V.mean(0))).sum(1).mean()), 1))
json.dump(I, open(MOL + '/miniaturi.json', 'w'), separators=(',', ':')); open(MOL + '/miniaturi.bin', 'wb').write(B); print(len(B))
