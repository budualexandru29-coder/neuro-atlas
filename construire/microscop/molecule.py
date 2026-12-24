"""Structuri reale de receptori, canale și transportori pentru microscop.

Intrare: fișiere PDB orientate față de membrană, din baza OPM (https://opm.phar.umich.edu),
descărcate într-un folder (argumentul 1). Coordonatele provin din Protein Data Bank (CC0).
Ieșire: date/molecule/<id>.json (urma Cα, direcția C=O, structura secundară, liganzii,
resturile care ating ligandul, cu distanțele măsurate) și date/molecule/index.json.

  python3 construire/microscop/molecule.py /tmp/pdb
"""
import json, sys, os
import numpy as np

IN = sys.argv[1]
OUT = os.path.join(os.path.dirname(__file__), '../../date/molecule')
AA = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L', LYS='K',
          MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V', YCM='C', DAL='A', MEA='F')
NUME3 = {k: k.capitalize() for k in AA}
RAZA_COV = dict(C=.77, N=.72, O=.70, S=1.03, P=1.07, F=.62, CL=1.0, BR=1.15, H=.35)

# id: (pdb, titlu, tip, {lanț: rol}, {cod ligand: nume}, (pdb inactiv, {lanț activ: lanț inactiv}, ce arată) sau None)
G = lambda r, a, b, g: {r: 'receptor', a: 'alfa', b: 'beta', g: 'gama'}
C = {
 'gabaa-diazepam': ('6x3x', 'Receptorul GABA-A α1β2γ2 cu GABA și diazepam', 'canal', dict(A='β2', B='α1', C='β2', D='α1', E='γ2'), {'ABU': 'GABA', 'DZP': 'Diazepam'}, ('6x3s', None, 'blocat cu bicuculină')),
 'gabaa-fenobarbital': ('6x3w', 'Receptorul GABA-A cu GABA și fenobarbital', 'canal', dict(A='β2', B='α1', C='β2', D='α1', E='γ2'), {'ABU': 'GABA', 'UQA': 'Fenobarbital'}, ('6x3s', None, 'blocat cu bicuculină')),
 'gabaa-propofol': ('6x3t', 'Receptorul GABA-A cu GABA și propofol', 'canal', dict(A='β2', B='α1', C='β2', D='α1', E='γ2'), {'ABU': 'GABA', 'PFL': 'Propofol'}, ('6x3s', None, 'blocat cu bicuculină')),
 'ampa': ('5weo', 'Receptorul AMPA (GluA2) deschis de glutamat', 'canal', dict(A='GluA2', B='GluA2', C='GluA2', D='GluA2'), {'GLU': 'Glutamat', 'CYZ': 'Ciclotiazidă'}, ('5wek', None, 'blocat cu antagonistul ZK200775')),
 'nmda-ketamina': ('7eu7', 'Receptorul NMDA uman GluN1-GluN2A cu ketamină', 'canal', dict(A='GluN1', B='GluN2A', C='GluN1', D='GluN2A'), {'GLU': 'Glutamat', 'GLY': 'Glicină', 'JC9': 'S-ketamină'}, None),
 'nmda-memantina': ('7sad', 'Receptorul NMDA GluN1a-GluN2B cu memantină', 'canal', dict(A='GluN1', B='GluN2B', C='GluN1', D='GluN2B'), {'377': 'Memantină'}, None),
 'nach-muscular': ('7ql6', 'Receptorul nicotinic muscular (Torpedo) cu carbacol', 'canal', dict(A='α', B='β', C='δ', D='α', E='γ'), {'CCE': 'Carbacol'}, ('7qko', None, 'în repaus, fără agonist')),
 'nach-nicotina': ('5kxi', 'Receptorul nicotinic neuronal α4β2 cu nicotină', 'canal', dict(A='α4', B='β2', C='β2', D='α4', E='β2'), {'NCT': 'Nicotină'}, None),
 'nach-curara': ('7sms', 'Receptorul nicotinic muscular (Torpedo), blocat de tubocurarină', 'canal', dict(A='α', B='δ', C='β', D='α', E='γ'), {'TC9': 'Tubocurarină'}, None),
 'glicina-stricnina': ('5cfb', 'Receptorul pentru glicină α3, blocat de stricnină', 'canal', dict(A='α3', B='α3', C='α3', D='α3', E='α3'), {'SY9': 'Stricnină'}, None),
 '5ht3': ('6dg8', 'Receptorul 5-HT3A cu serotonină', 'canal', dict(A='5-HT3A', B='5-HT3A', C='5-HT3A', D='5-HT3A', E='5-HT3A'), {'SRO': 'Serotonină'}, None),
 'd1': ('7f0t', 'Receptorul D1 cu dopamină și proteina Gs', 'gpcr', G('F', 'A', 'B', 'D'), {'LDP': 'Dopamină'}, None),
 'd2': ('6vms', 'Receptorul D2 cu bromocriptină și proteina Gi', 'gpcr', G('R', 'A', 'B', 'C'), {'08Y': 'Bromocriptină'}, ('6cm4', {'R': 'A'}, 'inactiv, cu risperidonă')),
 'd2-risperidona': ('6cm4', 'Receptorul D2 blocat de risperidonă', 'gpcr', dict(A='receptor'), {'8NU': 'Risperidonă'}, None),
 'd3-pramipexol': ('7cmu', 'Receptorul D3 cu pramipexol și proteina Gi', 'gpcr', G('R', 'A', 'B', 'C'), {'G6L': 'Pramipexol'}, None),
 'm1': ('6oij', 'Receptorul muscarinic M1 cu iperoxo și proteina G11', 'gpcr', G('R', 'A', 'B', 'G'), {'IXO': 'Iperoxo (agonist)'}, ('5cxv', {'R': 'A'}, 'inactiv, cu tiotropiu')),
 'beta1': ('7jjo', 'Receptorul β1 cu isoprenalină și proteina Gs', 'gpcr', G('R', 'A', 'B', 'G'), {'5FW': 'Isoprenalină'}, None),
 'beta2': ('3sn6', 'Receptorul β2 activ cu proteina Gs', 'gpcr', G('R', 'A', 'B', 'G'), {'P0G': 'BI-167107 (agonist)'}, ('2rh1', {'R': 'C'}, 'inactiv, cu carazolol')),
 'beta2-propranolol': ('6ps5', 'Receptorul β2 blocat de propranolol', 'gpcr', dict(A='receptor'), {'SNP': 'Propranolol'}, None),
 'alfa2a': ('7ej0', 'Receptorul α2A cu noradrenalină și proteina Go', 'gpcr', G('R', 'A', 'B', 'G'), {'E5E': 'Noradrenalină'}, None),
 '5ht1a': ('7e2y', 'Receptorul 5-HT1A cu serotonină și proteina Gi', 'gpcr', G('R', 'A', 'B', 'G'), {'SRO': 'Serotonină'}, None),
 '5ht2a': ('6wha', 'Receptorul 5-HT2A activ cu proteina Gq', 'gpcr', G('A', 'B', 'C', 'D'), {'U0G': 'Agonist 25CN-NBOH'}, ('6a93', {'A': 'A'}, 'inactiv, cu risperidonă')),
 '5ht2a-risperidona': ('6a93', 'Receptorul 5-HT2A blocat de risperidonă', 'gpcr', dict(A='receptor'), {'8NU': 'Risperidonă'}, None),
 '5ht1b-ergotamina': ('4iar', 'Receptorul 5-HT1B cu ergotamină', 'gpcr', dict(A='receptor'), {'ERM': 'Ergotamină'}, None),
 'mu': ('6dde', 'Receptorul opioid μ cu peptidul DAMGO și proteina Gi', 'gpcr', {**G('R', 'A', 'B', 'C'), 'D': 'peptid'}, {}, ('4dkl', {'R': 'A'}, 'inactiv, cu antagonistul β-FNA')),
 'mu-fentanil': ('8ef5', 'Receptorul opioid μ cu fentanil și proteina Gi', 'gpcr', G('R', 'A', 'B', 'C'), {'7V7': 'Fentanil'}, ('4dkl', {'R': 'A'}, 'inactiv, cu antagonistul β-FNA')),
 'gabab': ('7eb2', 'Receptorul GABA-B cu baclofen și proteina Gi', 'gpcr', dict(C='receptor', D='receptor2', A='alfa', B='beta', Y='gama'), {'2C0': 'Baclofen', 'FN0': 'Modulator BHFF'}, None),
 'mglu2': ('7mts', 'Receptorul metabotropic mGlu2 cu glutamat și proteina Gi', 'gpcr', dict(A='receptor', B='receptor2', C='alfa', D='beta', E='gama'), {'GLU': 'Glutamat', 'ZQY': 'Modulator alosteric'}, None),
 'a2a-cafeina': ('5mzp', 'Receptorul adenozinic A2A blocat de cafeină', 'gpcr', dict(A='receptor'), {'CFF': 'Cafeină'}, None),
 'ox2': ('7l1u', 'Receptorul OX2 cu orexina B', 'gpcr', {**G('R', 'A', 'B', 'C'), 'L': 'peptid'}, {}, None),
 'h1': ('7dfl', 'Receptorul H1 cu histamină și proteina Gq', 'gpcr', G('R', 'A', 'B', 'G'), {'HSM': 'Histamină'}, ('3rze', {'R': 'A'}, 'inactiv, cu doxepină')),
 'rodopsina': ('6oya', 'Rodopsina activată cu transducina', 'gpcr', G('R', 'A', 'B', 'G'), {'RET': 'Retinal all-trans'}, ('1u19', {'R': 'A'}, 'la întuneric, cu 11-cis-retinal')),
 'olfactiv': ('8f76', 'Receptorul olfactiv OR51E2 cu propionat', 'gpcr', G('A', 'X', 'Y', 'Z'), {'PPI': 'Propionat'}, None),
 'cgrp': ('6e3y', 'Receptorul CGRP cu peptidul CGRP și proteina Gs', 'gpcr', {**G('R', 'A', 'B', 'G'), 'P': 'peptid', 'E': 'RAMP1'}, {}, None),
 'sert-escitalopram': ('5i71', 'Transportorul serotoninei blocat de escitalopram', 'transportor', dict(A='SERT'), {'68P': 'Escitalopram', 'NA': 'Na⁺'}, None),
 'sert-paroxetina': ('5i6x', 'Transportorul serotoninei blocat de paroxetină', 'transportor', dict(A='SERT'), {'8PR': 'Paroxetină', 'NA': 'Na⁺', 'CL': 'Cl⁻'}, None),
 'dat-cocaina': ('4xp4', 'Transportorul dopaminei (Drosophila) blocat de cocaină', 'transportor', dict(A='DAT'), {'COC': 'Cocaină', 'NA': 'Na⁺', 'CL': 'Cl⁻'}, None),
 'dat-nortriptilina': ('4m48', 'Transportorul dopaminei (Drosophila) cu nortriptilină', 'transportor', dict(A='DAT'), {'21B': 'Nortriptilină', 'NA': 'Na⁺', 'CL': 'Cl⁻'}, None),
 'gat1-tiagabina': ('7sk2', 'Transportorul GABA GAT1 blocat de tiagabină', 'transportor', dict(A='GAT1'), {'TGI': 'Tiagabină'}, None),
 'eaat1': ('5llu', 'Transportorul glutamatului EAAT1 cu aspartat', 'transportor', dict(A='EAAT1', B='EAAT1', C='EAAT1'), {'ASP': 'L-aspartat', 'NA': 'Na⁺'}, None),
 'pompa-na-k': ('7e1z', 'Na⁺/K⁺-ATPaza umană cu trei ioni de sodiu', 'transportor', dict(A='α', B='β', C='FXYD'), {'NA': 'Na⁺', 'MG': 'Mg²⁺'}, None),
 'pompa-na-k-k': ('2zxe', 'Na⁺/K⁺-ATPaza cu doi ioni de potasiu', 'transportor', dict(A='α', B='β', G='FXYD'), {'K': 'K⁺', 'MG': 'Mg²⁺'}, None),
 'glut1': ('4pyp', 'Transportorul glucozei GLUT1', 'transportor', dict(A='GLUT1'), {'BNG': 'Nonil-glucozid'}, None),
 'pgp': ('3g5u', 'Glicoproteina P, pompa de eflux a barierei', 'transportor', dict(A='P-gp'), {}, None),
 'aqp4': ('3gd8', 'Aquaporina 4 umană', 'canal', dict(A='AQP4', B='AQP4', C='AQP4', D='AQP4'), {}, None),
 'nav-flecainida': ('6uz0', 'Canalul de sodiu Nav1.5 blocat de flecainidă în por', 'canal', dict(A='Nav1.5'), {'K4D': 'Flecainidă'}, None),
 'nav-ttx': ('6j8i', 'Canalul de sodiu Nav1.7 blocat de tetrodotoxină', 'canal', dict(A='Nav1.7', B='β1', C='β2'), {'9SR': 'Tetrodotoxină'}, None),
 'kv': ('2r9r', 'Canalul de potasiu Kv1.2-2.1', 'canal', dict(B='Kv', D='Kv', F='Kv', H='Kv'), {'K': 'K⁺'}, None),
 'kv7-retigabina': ('7cr2', 'Canalul Kv7.2 (KCNQ2) deschis de retigabină', 'canal', dict(A='Kv7.2', B='Kv7.2', C='Kv7.2', D='Kv7.2'), {'FBX': 'Retigabină'}, None),
 'cav22': ('7mix', 'Canalul de calciu Cav2.2 blocat de ziconotidă', 'canal', dict(A='α1', B='peptid', C='β3', D='α2δ'), {'CA': 'Ca²⁺'}, None),
 'cav-gabapentina': ('8fd7', 'Canalul Cav1.2 cu gabapentină pe subunitatea α2δ', 'canal', dict(K='α1', C='β3', D='α2δ'), {'GBN': 'Gabapentină', 'CA': 'Ca²⁺'}, None),
 'cav3': ('6kzp', 'Canalul de calciu de tip T Cav3.1 cu inhibitorul Z944', 'canal', dict(A='α1'), {'DZR': 'Z944', 'CA': 'Ca²⁺'}, None),
 'conexina': ('2zw3', 'Canalul joncțional de conexină 26', 'canal', {c: 'Cx26' for c in 'ABCDEFGHIJKL'}, {}, None),
 'trpv1': ('7lpe', 'Receptorul TRPV1 deschis de capsaicină și căldură', 'canal', dict(A='TRPV1', B='TRPV1', C='TRPV1', D='TRPV1'), {'4DY': 'Capsaicină'}, None),
 'piezo1': ('7wlt', 'Canalul mecanosensibil Piezo1', 'canal', dict(A='Piezo1', C='Piezo1', E='Piezo1'), {}, None),
 'tmc1': ('7usw', 'Complexul TMC-1 (C. elegans)', 'canal', dict(A='TMC-1', B='TMC-1', C='CALM-1', E='CALM-1', D='TMIE', F='TMIE'), {'CA': 'Ca²⁺'}, None),
 'girk': ('4kfm', 'Canalul de potasiu GIRK2 deschis de subunitățile βγ', 'canal', dict(A='GIRK2', C='GIRK2', F='GIRK2', J='GIRK2', B='beta', D='beta', H='beta', K='beta', G='gama', E='gama', I='gama', L='gama'), {'K': 'K⁺'}, None),
 'adenilat-ciclaza': ('6r3q', 'Adenilat-ciclaza AC9 activată de subunitatea αs', 'enzima', dict(A='AC9', B='alfa'), {'GSP': 'Analog de GTP'}, None),
 'gama-secretaza': ('6iyc', 'γ-secretaza cu fragmentul proteinei precursoare a amiloidului', 'enzima', dict(A='Nicastrină', B='Presenilină 1', C='APH-1', D='PEN-2', E='APP'), {}, None),
 'ache-donepezil': ('4ey7', 'Acetilcolinesteraza umană cu donepezil', 'enzima', dict(A='AChE'), {'E20': 'Donepezil'}, None),
 'maob-safinamida': ('2v5z', 'Monoaminoxidaza B cu safinamidă', 'enzima', dict(A='MAO-B', B='MAO-B'), {'SAG': 'Safinamidă', 'FAD': 'FAD'}, None),
 'maob-selegilina': ('2byb', 'Monoaminoxidaza B inhibată de selegilină', 'enzima', dict(A='MAO-B', B='MAO-B'), {'DPK': 'Selegilină (deprenil)', 'FAD': 'FAD'}, None),
}
IONI = {'NA', 'K', 'CA', 'MG', 'CL'}


def citeste(pid):
    lant, het, gros, vazut = {}, {}, None, set()
    for l in open(f'{IN}/{pid}.pdb', errors='ignore'):
        if l.startswith('ENDMDL'): break
        if '1/2 of bilayer' in l: gros = float(l.split(':')[1].split()[0])
        if l[:6] not in ('ATOM  ', 'HETATM'): continue
        rn, ch, nr, at = l[17:20].strip(), l[21], int(l[22:26]), l[12:16].strip()
        if rn in ('DUM', 'HOH') or l[16] not in ' A1': continue
        el = l[76:78].strip().upper() or at.lstrip('0123456789')[:1]
        if rn in IONI: el = rn
        if el in ('H', 'D'): continue
        cheie = (ch, nr, rn, at)
        if cheie in vazut: continue
        vazut.add(cheie)
        p = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if rn in AA and (l[:4] == 'ATOM' or rn in ('YCM', 'DAL', 'MEA')): lant.setdefault(ch, {}).setdefault(nr, [rn, {}])[1][at] = (p, el)
        else: het.setdefault((ch, nr, rn), {})[at] = (p, el)
    return lant, het, gros or 15.


def ss(ca, nr):
    """Structura secundară din distanțele Cα (criteriile P-SEA, Labesse 1997)."""
    n = len(ca); s = ['-'] * n
    d = lambda i, k: np.linalg.norm(ca[i] - ca[i + k]) if i + k < n and nr[i + k] - nr[i] == k else 99
    H = [i for i in range(n) if abs(d(i, 2) - 5.5) < .6 and abs(d(i, 3) - 5.3) < .7 and abs(d(i, 4) - 6.4) < .8]
    for i in H: s[i:i + 5] = ['H'] * 5
    for i in range(n):
        if abs(d(i, 2) - 6.7) < .6 and abs(d(i, 3) - 9.9) < .9 and abs(d(i, 4) - 12.4) < 1.2:
            for j in range(i, i + 5):
                if s[j] == '-': s[j] = 'E'
    return ''.join(s[:n])


def leg(at):
    P = np.array([a[0] for a in at]); L = []
    for i in range(len(at)):
        for j in range(i):
            if at[i][1] in IONI or at[j][1] in IONI: continue
            if np.linalg.norm(P[i] - P[j]) < (RAZA_COV.get(at[i][1], .77) + RAZA_COV.get(at[j][1], .77)) * 1.22: L.append([j, i])
    return L


def kabsch(A, B):
    a, b = A.mean(0), B.mean(0); U, S, V = np.linalg.svd((A - a).T @ (B - b))
    D = np.diag([1, 1, np.sign(np.linalg.det(V.T @ U.T))]); R = V.T @ D @ U.T
    return R, b - R @ a


def abatere(L, A, hm, tip):
    # potrivirea lanțurilor într-un homomer: permutarea circulară cu abaterea cea mai mică
    q = [(L[c][n][1]['CA'][0], A[h][n][1]['CA'][0]) for c, h in hm.items() for n in L[c] if n in A[h] and 'CA' in L[c][n][1] and 'CA' in A[h][n][1] and abs(L[c][n][1]['CA'][0][2]) < 14 and bun(tip, n)]
    a, b = np.array([x for x, _ in q]), np.array([y for _, y in q]); R, t = kabsch(b, a)
    return float(np.sqrt(((b @ R.T + t - a) ** 2).sum(1).mean()))


def bun(tip, nr): return not (tip == 'gpcr' and nr >= 900)


index = {}
r1 = lambda v: [int(round(x * 10)) for x in v]
for mid, (pid, titlu, tip, roluri, lignume, inact) in C.items():
    lant, het, gros = citeste(pid)
    rec = [c for c, r in roluri.items() if r not in ('alfa', 'beta', 'gama', 'peptid', 'RAMP1')]
    toate = np.array([a[1]['CA'][0] for c in rec for n, a in lant[c].items() if 'CA' in a[1] and bun(tip, n)])
    mem = toate[np.abs(toate[:, 2]) < gros + 4]; mem = mem if len(mem) > 20 else toate
    c0 = np.array([*mem[:, :2].mean(0), 0.]) if len(mem) else toate.mean(0) * [1, 1, 0]
    T = lambda p: (lambda q: np.array([q[0], q[2], -q[1]]))(np.array(p) - c0)  # y = axa membranei, spre exterior
    lan = []; alt = None
    if inact:
        alt = citeste(inact[0])[0]; hm = inact[1] or {c: c for c in roluri}
        omo = len(set(roluri.values())) == 1 and len(roluri) > 1; k0 = list(roluri)
        hm = min(([{c: k0[(i + j) % len(k0)] for i, c in enumerate(k0)} for j in range(len(k0))] if omo else [hm]), key=lambda h: abatere(lant, alt, h, tip))
        com = [(c, n) for c, h in hm.items() for n in lant[c] if n in alt[h] and 'CA' in lant[c][n][1] and 'CA' in alt[h][n][1] and lant[c][n][0] == alt[h][n][0] and bun(tip, n)]
        A = np.array([alt[hm[c]][n][1]['CA'][0] for c, n in com]); B = np.array([lant[c][n][1]['CA'][0] for c, n in com])
        w = np.abs(B[:, 2]) < 14; R, t = kabsch(A[w], B[w])
        for _ in range(4):  # suprapunere pe partea care nu se mișcă
            e = np.linalg.norm((A @ R.T + t) - B, axis=1); m = w & (e < max(1.5, np.median(e[w]) * 1.5)); R, t = kabsch(A[m], B[m])
        dep = None
        if tip == 'gpcr':  # capătul din celulă al helixului 6: poziția 6.30, cu 18 resturi înaintea lui Trp 6.48 din motivul CWxP
            rc = next(c for c, r in roluri.items() if r == 'receptor'); ns = [n for n in sorted(lant[rc]) if n < 900]; sq = ''.join(AA[lant[rc][n][0]] for n in ns)
            i = next((i for i in range(len(sq) - 3) if sq[i + 1] == 'W' and sq[i + 3] == 'P' and sq[i] in 'CSAT' and i > 120), None)
            if i is not None:
                n6 = ns[i + 1] - 18; a = alt[hm[rc]].get(n6); b = lant[rc].get(n6)
                if a and b: dep = float(np.linalg.norm(R @ np.array(a[1]['CA'][0]) + t - np.array(b[1]['CA'][0]))); print('  6.30 =', b[0], n6)
    for ch, rol in roluri.items():
        nr = [n for n in sorted(lant[ch]) if {'CA', 'C', 'O'} <= set(lant[ch][n][1]) and bun(tip, n)]
        ca = np.array([lant[ch][n][1]['CA'][0] for n in nr]); o = np.array([np.subtract(lant[ch][n][1]['O'][0], lant[ch][n][1]['C'][0]) for n in nr])
        x = dict(l=ch, rol=rol, nr=nr, aa=''.join(AA[lant[ch][n][0]] for n in nr), ss=ss(ca, nr),
                 ca=[v for p in ca for v in r1(T(p))], o=[int(round(v * 80)) for p in o for v in (p[0], p[2], -p[1])])
        if alt and ch in hm:
            H = alt[hm[ch]]; D = np.full((len(nr), 3), np.nan)
            for i, n in enumerate(nr):
                if n in H and 'CA' in H[n][1] and H[n][0] == lant[ch][n][0]:
                    D[i] = R @ np.array(H[n][1]['CA'][0]) + t - ca[i]
                    if np.linalg.norm(D[i]) > 22: D[i] = np.nan
            ok = ~np.isnan(D[:, 0]); ii = np.arange(len(nr))
            if ok.sum() > 20:
                for k in range(3): D[:, k] = np.interp(ii, ii[ok], D[ok, k])
                x['d'] = [v for p in D for v in r1((p[0], p[2], -p[1]))]
        lan.append(x)
    # liganzii care ating lanțurile păstrate, cu resturile din jur
    toti = [(c, n, a, p, el) for c in roluri for n, (rn, at) in lant[c].items() for a, (p, el) in at.items() if bun(tip, n)]
    XP = np.array([t[3] for t in toti]); ligs = []
    pep = [c for c, r in roluri.items() if r == 'peptid' and tip == 'gpcr']
    surse = [(k, v) for k, v in het.items() if k[2] in lignume]
    for c in pep: surse.append(((c, 0, 'PEP'), {f'{n}{a}': pe for n, (rn, at) in lant[c].items() for a, pe in at.items()}))
    for (ch, n, cod), at in surse:
        A = [(p, el) for p, el in at.values()]; P = np.array([a[0] for a in A])
        d = np.linalg.norm(XP[:, None] - P[None], axis=2); d[[i for i, t in enumerate(toti) if t[0] == ch and cod == 'PEP']] = 99
        if d.min() > 6: continue
        cont = {}
        for i, j in zip(*np.where(d < 4.2)): cont.setdefault(toti[i][:2], []).append((float(d[i, j]), i, j))
        lst = []
        for (c, m), v in sorted(cont.items(), key=lambda kv: min(kv[1])[0])[:16]:
            rn, ra = lant[c][m]; nume = list(ra); AT = [ra[a] for a in nume]
            polar = [(x, toti[i][2], j) for x, i, j in sorted(v) if x < 3.6 and toti[i][4] in 'NOS' and A[j][1] in ('N', 'O', 'F', 'NA', 'K', 'CA', 'MG')][:1]
            lst.append(dict(r=NUME3[rn] + str(m), l=c, d=round(min(v)[0], 1), at=[[e, *r1(T(p))] for p, e in AT], leg=leg(AT),
                            polar=[[nume.index(a), int(j), round(x, 1)] for x, a, j in polar]))
        ligs.append(dict(cod=cod, nume=lignume.get(cod, 'Peptidul agonist'), l=ch, ion=cod in IONI, at=[[e, *r1(T(p))] for p, e in A], leg=leg(A), contacte=[] if cod in IONI else lst))
    d = dict(id=mid, pdb=pid.upper(), titlu=titlu, tip=tip, membrana=gros, lanturi=lan, liganzi=ligs)
    if inact: d['inactiv'] = dict(pdb=inact[0].upper(), nota=inact[2], **(dict(deplasare=round(dep, 1)) if dep else {}))
    # diazepamul apare și în situri transmembranare; primul trebuie să fie situl clasic, dintre subunitățile α și γ (His102)
    if mid == 'gabaa-diazepam': d['liganzi'].sort(key=lambda l: (l['nume'] != 'Diazepam', all(c['r'] != 'His102' for c in l['contacte'])))
    # tubocurarina se vede și în por și în membrană; aici rămân cele două situri ale acetilcolinei (Trp149)
    if mid == 'nach-curara': d['liganzi'] = [l for l in d['liganzi'] if any(c['r'] == 'Trp149' for c in l['contacte'])]
    json.dump(d, open(f'{OUT}/{mid}.json', 'w'), ensure_ascii=False, separators=(',', ':'))
    index[mid] = dict(pdb=d['pdb'], titlu=titlu, tip=tip, liganzi=sorted({l['nume'] for l in ligs}), **({'inactiv': d['inactiv']} if inact else {}))
    print(mid, pid, len(lan), 'lanțuri', {l['cod']: len(l['contacte']) for l in ligs}, d.get('inactiv', {}).get('deplasare'), os.path.getsize(f'{OUT}/{mid}.json') // 1024, 'KB')
json.dump(dict(sursa='Protein Data Bank (CC0), orientate în membrană de baza OPM', citare='Berman HM et al., Nucleic Acids Res 2000;28:235-242. Lomize MA et al., Nucleic Acids Res 2012;40:D370-D376.', date=index), open(f'{OUT}/index.json', 'w'), ensure_ascii=False, indent=0)
