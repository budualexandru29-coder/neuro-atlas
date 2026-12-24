"""Pregătește morfologiile neuronale pentru microscop: centrează pe corpul celular, întoarce dendritele apicale în sus
și rărește punctele (Douglas-Peucker pe fiecare ramură), păstrând toate bifurcațiile și terminațiile.
  python3 construire/microscop/morfologii.py <folderul cu fișierele SWC și manifest.json>"""
import json, sys, os
import numpy as np
I = sys.argv[1]; O = os.path.join(os.path.dirname(__file__), '../../date/morfologii')
C = {'purkinje': ('purkinje_uman_simplificat.swc', .9, 'Celulă Purkinje umană, reconstruită din țesut de autopsie (Masoli și colab., 2024)'),
     'ca1': ('piramidal_CA1_sobolan.swc', .5, 'Neuron piramidal CA1 de șobolan (Golding și colab., 2005)'),
     'spinos': ('neuron_spinos_mediu_soarece.swc', .2, 'Neuron spinos mediu de șoarece, cu receptor D1'),
     'dopaminergic': ('neuron_dopaminergic_substanta_neagra_soarece.swc', .4, 'Neuron dopaminergic de șoarece, din substanța neagră; axonul reconstruit este incomplet'),
     'granular': ('neuron_granular_cerebelos_uman_1.swc', .1, 'Neuron granular cerebelos uman; axonul reconstruit este incomplet'),
     'granular-dintat': ('granular_girus_dintat_sobolan_1.swc', .1, 'Neuron granular de șobolan, din girusul dințat (Rihn și Claiborne, 1990)'),
     'motoneuron': ('motoneuron_spinal_pisica_2.swc', 1.2, 'Motoneuron α lombar de pisică (Alvarez și colab., 1998)'),
     'piramidal-l3': ('allen_piramidal_L3_uman_571735073.swc', .6, 'Neuron piramidal uman din stratul 3, girus temporal mijlociu (Allen, celula 571735073)'),
     'piramidal-l5': ('allen_piramidal_L5_uman_529863215.swc', .6, 'Neuron piramidal uman din stratul 5, girus temporal mijlociu (Allen, celula 529863215)'),
     'interneuron-aspinos': ('allen_interneuron_aspinos_uman_529807751.swc', 1.1, 'Interneuron uman cu dendrite aspinoase, stratul 3 (Allen, celula 529807751)')}
def rdp(P, tol):
    k = np.zeros(len(P), bool); k[[0, -1]] = 1; st = [(0, len(P) - 1)]
    while st:
        a, b = st.pop()
        if b - a < 2: continue
        d = P[b] - P[a]; L = np.linalg.norm(d); Q = P[a + 1:b] - P[a]
        e = np.linalg.norm(np.cross(Q, d), axis=1) / L if L > 1e-6 else np.linalg.norm(Q, axis=1)
        i = int(e.argmax())
        if e[i] > tol: k[a + 1 + i] = 1; st += [(a, a + 1 + i), (a + 1 + i, b)]
    return k
M = {f['fisier']: f for f in json.load(open(f'{I}/manifest.json'))['fisiere']}; out = []
for ch, (f, tol, desc) in C.items():
    N = {}
    for l in open(f'{I}/{f}'):
        if l.strip() and l[0] != '#': v = l.split(); N[int(v[0])] = [int(v[1]), np.array([*map(float, v[2:5])]), float(v[5]), int(v[6])]
    kids = {k: [] for k in N}; [kids[a[3]].append(k) for k, a in N.items() if a[3] in N]
    so = next(k for k, a in N.items() if a[0] == 1 and a[3] not in N) if any(a[0] == 1 and a[3] not in N for a in N.values()) else next(k for k, a in N.items() if a[0] == 1)
    cs = N[so][1].copy(); T = [a[1] - cs for a in N.values() if a[0] == 4] or [a[1] - cs for a in N.values() if a[0] == 3]
    d = np.mean(T, 0)[:2]; d = d / np.linalg.norm(d); R = np.array([[d[1], -d[0], 0], [d[0], d[1], 0], [0, 0, 1]]) if ch not in ('spinos', 'motoneuron') else np.eye(3)
    for a in N.values(): a[1] = R @ (a[1] - cs)
    keep = [(so, -1)]; new = {}; st = [(so, c) for c in kids[so]]; lines = []; idn = 1; new[so] = 1
    lines.append((1, 1, N[so][1], N[so][2], -1))
    while st:
        p, c = st.pop(); br = [p, c]
        while len(kids[br[-1]]) == 1: br.append(kids[br[-1]][0])
        k = rdp(np.array([N[x][1] for x in br]), tol); par = new[p]
        for x, ok in zip(br[1:], k[1:]):
            if ok: idn += 1; new[x] = idn; lines.append((idn, N[x][0], N[x][1], N[x][2], par)); par = idn
        st += [(br[-1], c2) for c2 in kids[br[-1]]]
    m = M[f]
    with open(f'{O}/{ch}.swc', 'w') as w:
        w.write(f"# {desc}\n# {m['articol']}\n# {m['url']}\n# {m['licenta'][:200]}\n# Modificat: centrat, rotit, puncte rarite cu toleranta {tol} um\n")
        for i, t, p, r, q in lines: w.write(f'{i} {t} {p[0]:.1f} {p[1]:.1f} {p[2]:.1f} {r:.2f} {q}\n')
    out.append(dict(cheie=ch, fisier=ch + '.swc', descriere=desc, specie=m['specie'], articol=m['articol'], sursa=m['sursa_reconstructiei'], url=m['url'], licenta=m['licenta'], modificari=f'centrat, rotit, puncte rărite cu toleranța {tol} µm'))
    print(ch, len(N), '→', len(lines), os.path.getsize(f'{O}/{ch}.swc') // 1024, 'KB', sum(1 for l in lines if l[1] == 2))
json.dump(dict(fisiere=out), open(f'{O}/manifest.json', 'w'), ensure_ascii=False, indent=1)
