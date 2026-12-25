"""Celule reale și o felie reală de scoarță umană, din setul public H01 (Shapson-Coe et al., Science 2024, 10.1126/science.adk4858).

Scrie în date/em:
  cel-<nume>.bin   suprafața unei celule: Int16 xyz, ds, spin (câte 5), Uint16 triunghiuri, apoi lanțurile scheletului: Int16 x, y, z, ds (0,1 µm), rază (0,01 µm)
  scoarta.bin      somele din felie: Int16 x, y, z (0,1 µm) și cod (strat * 16 + tip)
  arbori.bin       neuroni întregi din felie, ca lanțuri de puncte: Int16 x, y, z (0,1 µm) și rază (0,01 µm)
  celule.json      cuprinsul
spin = 0 pe trunchi, altfel un număr 1..1000 al spinului, ca pierderea spinilor să poată fi arătată.
Axele: y spre pia, x de-a lungul straturilor, z grosimea feliei. ds = drumul de la corp în µm: pozitiv pe axon, negativ pe dendrite.
Rulare: python celule.py <somas.csv> <segmente.json> [parte]; are nevoie de cloud-volume, fast-simplification, scipy.
"""
import csv, json, os, sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import numpy as np
import fast_simplification as fs
from cloudvolume import CloudVolume
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree

BAZA = 'https://storage.googleapis.com/h01-release/data/20210601/'
IES = os.path.join(os.path.dirname(__file__), '../../date/em')
A = np.radians(34)
ROT = np.array([[np.sin(A), np.cos(A), 0], [np.cos(A), -np.sin(A), 0], [0, 0, -1.]])
# nume: (segment, triunghiuri, cu ds)
EROI = {'piramidal': (2454238950, 118000, True), 'astrocit': (60435190707, 60000, False),
        'astrocit-vas': (52119468840, 60000, False), 'microglie': (46908546516, 34000, False), 'microglie-mic': (46908546516, 7000, False), 'astrocit-mic': (60435190707, 18000, False), 'oligodendrocit': (32577067625, 14000, False)}
FEL = dict(s=(1450, 3100), t=(-120, 2330))
STRAT = {'Layer 1': 1, 'Layer 2': 2, 'Layer 3': 3, 'Layer 4': 4, 'Layer 5': 5, 'Layer 6': 6, 'White matter': 7}
TIP = {'PYRAMIDAL': 1, 'INTERNEURON': 2, 'SPINY_STELLATE': 3, 'SPINY_ATYPICAL': 3, 'ASTROCYTE': 4, 'OLIGO': 5, 'MG_OPC': 6, 'BLOOD_VESSEL_CELL': 7}


def vol(c):
    return CloudVolume(BAZA + c, use_https=True, progress=False, fill_missing=True)


def some(cale):
    P = {}
    for r in csv.DictReader(open(cale)):
        P.setdefault(r['c3_rep_strict'], (np.array([float(r['x']) * 8, float(r['y']) * 8, float(r['z']) * 33]) / 1000, r['celltype'], r['layer']))
    return P


def schelet(seg, p0):
    """Scheletul celulei ca arbore pornit din corp: puncte (µm), rază, distanța pe drum, părinte, axon da/nu."""
    k = vol('c3').skeleton.get(seg); V = k.vertices / 1000.; E = k.edges.astype(np.int64); n = len(V)
    w = np.linalg.norm(V[E[:, 0]] - V[E[:, 1]], axis=1) + 1e-6
    G = coo_matrix((w, (E[:, 0], E[:, 1])), (n, n)).tocsr()
    _, c = connected_components(G, False); mare = np.argmax(np.bincount(c)); ok = np.where(c == mare)[0]
    r = k.radius / 1000.; d = np.linalg.norm(V[ok] - p0, axis=1); src = ok[np.argmax(r[ok] * (d < 14))]
    D, P = dijkstra(G, False, src, return_predecessors=True); return V, r, D, P, src


def axoni(V, r, D, P, src):
    """Ramura care pornește din corp și este etichetată axon în subcompartments primește True până la capăt."""
    v = vol('c3/subcompartments'); rez = np.array(v.mip_resolution(3)) / 1000.; ok = np.isfinite(D); ax = np.zeros(len(V), bool)
    idx = np.where(ok & (D > 14) & (D < 90))[0]; q = (V[idx] / rez).astype(int); ch = {}
    for i, a in enumerate(map(tuple, q // 64)): ch.setdefault(a, []).append(i)
    lab = np.zeros(len(idx), int)

    def ia(a):
        b = np.array(a) * 64; e = np.minimum(b + 64, v.mip_volume_size(3)); return a, np.asarray(v.download([slice(int(x), int(y)) for x, y in zip(b, e)], mip=3))[..., 0]
    with ThreadPoolExecutor(8) as ex:
        for a, x in ex.map(ia, ch): i = np.array(ch[a]); z = np.minimum(q[i] - np.array(a) * 64, np.array(x.shape) - 1); lab[i] = x[z[:, 0], z[:, 1], z[:, 2]]
    # subarborele cel mai lung, pornit la mai puțin de 60 µm de corp, în care majoritatea punctelor sunt axon
    o = np.argsort(D); o = o[np.isfinite(D[o])]; bun = np.zeros(len(V)); tot = np.zeros(len(V)); bun[idx] = np.isin(lab, (100, 105, 1100, 1101)); tot[idx] = lab > 0
    for i in o[::-1]:
        if P[i] >= 0: bun[P[i]] += bun[i]; tot[P[i]] += tot[i]
    cand = [i for i in o if D[i] < 60 and tot[i] > 60 and bun[i] / tot[i] > .72]
    if not cand: return ax, 'fără axon'
    r0 = max(cand, key=lambda i: (tot[i], -D[i])); sub = np.zeros(len(V), bool); sub[r0] = True
    for i in o:
        if P[i] >= 0 and sub[P[i]]: sub[i] = True
    return sub, dict(start=round(float(D[r0]), 1), puncte=int(tot[r0]), axon=round(float(bun[r0] / tot[r0]), 2), lung=round(float(D[sub].max()), 1), ais=int((lab == 105).sum()))


def lanturi(V, r, D, P, src):
    """Arborele ca lanțuri simplificate (x, y, z, rază, drum); ramurile mai scurte de 7 µm, adică spinii, cad."""
    ok = np.isfinite(D); o = np.argsort(-np.where(ok, D, -1)); o = o[:ok.sum()]; vaz = np.zeros(len(V), bool); L = []; vaz[src] = True
    for i in o:
        if vaz[i]: continue
        l = [i]
        while not vaz[l[-1]]: vaz[l[-1]] = True; l.append(P[l[-1]])
        if D[l[0]] - D[l[-1]] > 7: L.append(l[::-1])
    ies = []
    for l in L:
        l = np.array(l); rr = np.convolve(np.pad(r[l], 4, 'edge'), np.ones(9) / 9, 'valid'); X = V[l]; tin = [0, len(l) - 1]; st = [(0, len(l) - 1)]
        while st:
            i, j = st.pop()
            if j - i < 2: continue
            t = X[j] - X[i]; n = np.linalg.norm(t) + 1e-9; h = np.linalg.norm(np.cross(X[i + 1:j] - X[i], t / n), axis=1) if n > 1e-6 else np.linalg.norm(X[i + 1:j] - X[i], axis=1); m = int(np.argmax(h))
            if h[m] > 1.8: tin.append(i + 1 + m); st += [(i, i + 1 + m), (i + 1 + m, j)]
        tin = sorted(set(tin)); ies.append(np.c_[X[tin], np.minimum(rr[tin], 6), D[l[tin]]])
    return ies


def erou(a):
    nume, seg, tinta, cu, p0 = a; v = vol('c3')
    for lod in ((3, 2, 1, 0) if nume.startswith(('p', 'a')) else (1, 2, 0)):
        try: m = v.mesh.get(seg, lod=lod); break
        except Exception: continue
    m = m[seg] if isinstance(m, dict) else m; X = np.asarray(m.vertices, np.float64) / 1000.; F = np.asarray(m.faces).reshape(-1, 3).astype(np.int64)
    X, u = np.unique(X.round(4), axis=0, return_inverse=True); F = u.reshape(-1)[F]; F = F[(F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 0] != F[:, 2])]
    _, c = connected_components(coo_matrix((np.ones(len(F) * 2), (np.r_[F[:, 0], F[:, 1]], np.r_[F[:, 1], F[:, 2]])), (len(X), len(X))), False)
    nr = np.bincount(c[F[:, 0]], minlength=c.max() + 1); F = F[nr[c[F[:, 0]]] > (400 if cu else 900)]  # firimiturile de segmentare
    X, F = fs.simplify(X.astype(np.float32), F.astype(np.int32), target_count=min(tinta, len(F) - 1), agg=5); X = X.astype(np.float64)
    fol = np.unique(F); mp = np.full(len(X), -1); mp[fol] = np.arange(len(fol)); X = X[fol]; F = mp[F]; assert len(X) < 65536, (nume, len(X))
    ds = np.zeros(len(X)); spin = np.zeros(len(X)); inf = {}; L = []
    if cu:
        V, r, D, P, src = schelet(seg, p0); ax, inf = axoni(V, r, D, P, src); d, i = cKDTree(V).query(X); q = D[i]; e = ~np.isfinite(q); q[e] = np.linalg.norm(X[e] - p0, axis=1); ds = np.where(ax[i], q, -q); ds[q < 9] = .01; c0 = V[src]
        L = lanturi(V, r, D, P, src); T = np.concatenate([np.c_[np.linspace(l[a, :3], l[a + 1, :3], 24), np.linspace(l[a, 3], l[a + 1, 3], 24)] for l in L for a in range(len(l) - 1)])
        # spini: punctele depărtate de axul dendritei; fiecare grup legat primește un număr
        dt, it = cKDTree(T[:, :3]).query(X); sp = (dt > T[it, 3] + .45) & (q > 16); e = np.r_[F[:, :2], F[:, 1:]]; e = e[sp[e[:, 0]] & sp[e[:, 1]]]; _, gr = connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), (len(X), len(X))), False); spin = np.where(sp, gr * 7919 % 1000 + 1, 0)
        inf = dict(axon=inf, spini=len(np.unique(gr[sp])))
    else: c0 = p0
    Y = (X - c0) @ ROT.T; sc = float(np.abs(Y).max() / 32000)
    f = np.c_[Y / sc, np.clip(ds * 20, -32000, 32000), spin].round().astype('<i2')
    if np.linalg.det(ROT) < 0: F = F[:, ::-1]
    ordine = np.argsort(F.min(1), kind='stable'); F = F[ordine]
    with open(f'{IES}/cel-{nume}.bin', 'wb') as g: g.write(f.tobytes()); g.write(F.astype('<u2').tobytes()); [g.write(np.c_[(l[:, :3] - c0) @ ROT.T * 10, l[:, 4] * 10, l[:, 3] * 100].round().astype('<i2').tobytes()) for l in L]
    return nume, dict(lan=[len(l) for l in L], seg=str(seg), v=len(X), t=len(F), sc=sc, min=Y.min(0).round(1).tolist(), max=Y.max(0).round(1).tolist()), inf


def arbore(a):
    seg, p0 = a
    try: return seg, lanturi(*schelet(seg, p0)), None
    except Exception as e: return seg, None, repr(e)[:80]


def felie(P, S):
    L = []; c = lambda p: ROT @ p
    for s, (p, t, l) in P.items():
        if t in TIP and l in STRAT:
            q = c(p)
            if FEL['s'][0] < q[0] < FEL['s'][1] and FEL['t'][0] < q[1] < FEL['t'][1]: L.append((s, q, TIP[t], STRAT[l]))
    m = np.array([(FEL['s'][0] + FEL['s'][1]) / 2, (FEL['t'][0] + FEL['t'][1]) / 2, -87])
    Q = np.array([x[1] for x in L]) - m; cod = np.array([x[3] * 16 + x[2] for x in L]); np.c_[Q * 10, cod].round().astype('<i2').tofile(f'{IES}/scoarta.bin')
    lim = [[float(np.percentile(Q[cod // 16 == k, 1], z)) for z in (3, 97)] for k in range(1, 8)]
    # neuronii: cei mai compleți din fiecare strat, răspândiți de-a lungul feliei
    al = []
    for st, tip, nr in ((2, 1, 9), (3, 1, 12), (4, 1, 5), (4, 3, 4), (5, 1, 11), (6, 1, 6), (2, 2, 3), (3, 2, 3), (4, 2, 3), (5, 2, 3)):
        C = [(S.get(x[0], [0, {'NDe': 0}])[1]['NDe'], x) for x in L if x[2] == tip and x[3] == st and S.get(x[0], [0, {'NVx': 9e99}])[1]['NVx'] < 1.3e10]; C.sort(key=lambda a: -a[0]); luat = []
        for n, x in C:
            if all(abs(x[1][0] - y[1][0]) > 1300 / nr * .55 for y in luat): luat.append(x)
            if len(luat) == nr: break
        al += luat
    return L, m, lim, al


if __name__ == '__main__':
    P = some(sys.argv[1]); S = json.load(open(sys.argv[2])); parte = sys.argv[3] if len(sys.argv) > 3 else 'tot'; cale = f'{IES}/celule.json'; J = json.load(open(cale)) if os.path.exists(cale) else {'celule': {}}
    if parte in ('tot', 'eroi') or parte.split(',')[0] in EROI:
        T = [(n, s, t, c, P[str(s)][0]) for n, (s, t, c) in EROI.items() if s and (parte in ('tot', 'eroi') or n in parte.split(','))]
        with ProcessPoolExecutor(3) as ex:
            for n, d, inf in ex.map(erou, T): J['celule'][n] = d; print(n, d, inf, flush=True)
    if parte in ('tot', 'felie'):
        L, m, lim, al = felie(P, S); print(len(L), lim, len(al), flush=True); bu, N = [], []
        with ProcessPoolExecutor(4) as ex: R = list(ex.map(arbore, [(int(x[0]), P[x[0]][0]) for x in al]))
        for x, (s, ies, inf) in zip(al, R):
            if ies is None: print(s, inf); continue
            lan = []
            for l in ies: Y = l[:, :3] @ ROT.T - m; bu.append(np.c_[Y * 10, l[:, 3] * 100].round().astype('<i2')); lan.append(len(l))
            N.append(dict(seg=str(s), strat=x[3], tip=x[2], corp=(x[1] - m).round(1).tolist(), lan=lan))
        np.concatenate(bu).tofile(f'{IES}/arbori.bin'); J['felie'] = dict(some=len(L), limite=lim, neuroni=N, lat=FEL['s'][1] - FEL['s'][0], inalt=FEL['t'][1] - FEL['t'][0]); print(sum(len(b) for b in bu), 'puncte', len(N), 'neuroni')
    json.dump(J, open(cale, 'w'), separators=(',', ':')); print({f: os.path.getsize(f'{IES}/{f}') for f in sorted(os.listdir(IES))})
