# -*- coding: utf-8 -*-
"""Cele patru verificări cerute. Rulează din folderul verificare: python3 verifica.py"""
import json, math, subprocess, unicodedata, sys, pathlib
R = pathlib.Path(__file__).resolve().parent.parent
rap = []
def sectiune(t): rap.append('\n## ' + t)
def linie(ok, t): rap.append(('- [TRECUT] ' if ok else '- [PICAT] ') + t); return ok
def norm(s): return ''.join(c for c in unicodedata.normalize('NFD', s.lower()) if unicodedata.category(c) != 'Mn')

trecute = []

# 1. Hodgkin-Huxley: viteza de conducere
sectiune('1. Modelul Hodgkin-Huxley reproduce viteza din articolul din 1952')
js = "import {simulateAxon} from '../sim/hh.js';console.log(JSON.stringify(simulateAxon({T:18.5}).velocity))"
v = float(json.loads(subprocess.run(['node','--input-type=module','-e',js],cwd=R/'verificare',capture_output=True,text=True,check=True).stdout))
dev = abs(v - 18.8) / 18.8 * 100
trecute.append(linie(dev <= 5, f'Viteza calculată {v:.2f} m/s la 18,5 °C, față de 18,8 m/s raportată de Hodgkin și Huxley (1952, p. 530). Abatere {dev:.2f} %, limita cerută 5 %.'))

# 2. Potențiale de echilibru și curbe doză-răspuns, față de un calcul independent
sectiune('2. Potențialele de echilibru și curbele doză-răspuns, față de calcule independente')
js = """import {nernst, ghk} from '../sim/ghk.js';import {hill, competitive, pToM} from '../sim/dose.js';
console.log(JSON.stringify({ek:nernst(1,4,140),ena:nernst(1,145,12),ecl:nernst(-1,116,10),
 vm:ghk({P:{K:1,Na:0.04,Cl:0.45},out:{K:4,Na:145,Cl:116},inn:{K:140,Na:12,Cl:10}}),
 h:hill(1e-9,1e-9),h2:hill(3e-9,1e-9),c:competitive(1e-9,1e-9,1e-8,1e-8),m:pToM(9)}))"""
o = json.loads(subprocess.run(['node','--input-type=module','-e',js],cwd=R/'verificare',capture_output=True,text=True,check=True).stdout)
Rg, F, T = 8.314462618, 96485.33212, 310.15
nernst = lambda z, out, inn: 1000 * Rg * T / (z * F) * math.log(out / inn)
for nume, got, exp in [('E(K⁺), 4/140 mM', o['ek'], nernst(1,4,140)), ('E(Na⁺), 145/12 mM', o['ena'], nernst(1,145,12)), ('E(Cl⁻), 116/10 mM', o['ecl'], nernst(-1,116,10))]:
    trecute.append(linie(abs(got-exp) < 0.01, f'{nume}: simularea dă {got:.2f} mV, calculul independent din ecuația Nernst dă {exp:.2f} mV.'))
a = 1*4 + 0.04*145 + 0.45*10; b = 1*140 + 0.04*12 + 0.45*116
vm = 1000*Rg*T/F*math.log(a/b)
trecute.append(linie(abs(o['vm']-vm) < 0.01, f'Repausul prin Goldman-Hodgkin-Katz: simularea dă {o["vm"]:.2f} mV, calculul independent dă {vm:.2f} mV.'))
trecute.append(linie(abs(o['h']-0.5) < 1e-12, f'Curba Hill la concentrație egală cu EC50: {o["h"]*100:.3f} % din efectul maxim, așteptat 50 %.'))
trecute.append(linie(abs(o['h2']-0.75) < 1e-12, f'Curba Hill la 3 × EC50: {o["h2"]*100:.3f} %, așteptat 75 % pentru n = 1.'))
dr = 1 + 1e-8/1e-8
trecute.append(linie(abs(o['c']-1/(1+dr)) < 1e-12, f'Antagonist competitiv, raport de doze {dr:.0f} (Gaddum-Schild): efect {o["c"]*100:.2f} %, așteptat {100/(1+dr):.2f} %.'))
trecute.append(linie(abs(o['m']-1e-9) < 1e-18, 'Conversia p → molar: p9 dă 1 nM.'))
# afinitățile publicate: p față de valoarea în nM din aceeași bază de date
import csv, re, html
src = pathlib.Path('/mnt/project-files/uploads/hearth/f2a62577-50b9-4c55-ae82-0e571428fc6a')
F2 = json.load(open(R/'date/farmacologie.json'))
if src.exists():
    fh = open(src, encoding='utf-8-sig'); next(fh)
    gre = []
    tin = {t: set(l) for t, l in F2['date'].items()}
    for x in csv.DictReader(fh):
        t = re.sub('<[^>]+>', '', html.unescape(x['Target']))
        if t in tin and x['Ligand'] in tin[t] and x['Target Species'] == 'Human' and x['Affinity Median'] and x['Original Affinity Median nm']:
            p, nm = float(x['Affinity Median']), float(x['Original Affinity Median nm'])
            if nm > 0 and abs(p - (9 - math.log10(nm))) > 0.051: gre.append(f'{t}/{x["Ligand"]}: p={p}, {nm} nM')
    trecute.append(linie(not gre, f'Afinitățile din atlas: valoarea p și valoarea în nM din Guide to Pharmacology coincid prin p = 9 − log10(nM), pentru toate perechile verificate. Nepotriviri: {len(gre)}.'))
else:
    rap.append('- [NEVERIFICAT] Tabelul original Guide to Pharmacology nu este pe acest calculator, deci recalculul p ↔ nM nu a putut fi rulat acum.')

# 3. Fiecare subiect din tematică are o pagină
sectiune('3. Fiecare subiect din tematică are o pagină')
H = json.load(open(R/'date/harta.json')); P = json.load(open(R/'date/pagini.json'))
lipsa = [s['id'] for s in H['subiecte'] if s['id'] not in P]
trecute.append(linie(not lipsa, f'{len(H["subiecte"])} subiecte în hartă, {len(P)} pagini scrise. Subiecte fără pagină: {len(lipsa)}.'))
goale = [i for i, c in P.items() if not c['puncte'] or not c.get('rezumat') or not c['intrebari'] or not c['simplificari']]
trecute.append(linie(not goale, f'Fiecare pagină are rezumat, afirmații cu sursă, ce simplifică și întrebări. Pagini incomplete: {len(goale)}.'))
part = [i for i, c in P.items() if c.get('lipseste')]
rap.append(f'- Pagini cu lipsuri declarate: {len(part)}' + (': ' + ', '.join(part) if part else '.'))
fara3d = [i for i, c in P.items() if not c.get('ids')]
trecute.append(linie(not fara3d, f'Fiecare pagină este legată de cel puțin o structură din modelul 3D. Pagini nelegate: {len(fara3d)}.'))
A = {s['id'] for s in json.load(open(R/'data/atlas.json'))['structuri']} | {n['id'] for n in json.load(open(R/'data/atlas.json'))['meta']['arbore']}
rupte = sorted({i for c in P.values() for i in c.get('ids', []) if i not in A})
trecute.append(linie(not rupte, f'Toți identificatorii folosiți există în modelul anatomic. Identificatori inexistenți: {len(rupte)}.'))
S = json.load(open(R/'date/surse.json'))
fs = [(i, p['text'][:60]) for i, c in P.items() for p in c['puncte'] if not p['surse'] or any(q not in S for q in p['surse'])]
trecute.append(linie(not fs, f'Fiecare afirmație are cel puțin o sursă înregistrată. Afirmații fără sursă validă: {len(fs)}.'))
necitite = [q for q, v in S.items() if not v.get('citit')]
folosite = {q for c in P.values() for p in c['puncte'] for q in p['surse']}
trecute.append(linie(not (folosite & set(necitite)), f'Nicio afirmație nu citează o sursă necitită. Surse necitite, deci nefolosite: {", ".join(necitite) or "niciuna"}.'))
nc = sum(1 for c in P.values() for p in c['puncte'] if all(S[q].get('curs') for q in p['surse']))
tot = sum(len(c['puncte']) for c in P.values())
rap.append(f'- {tot} afirmații în total, dintre care {nc} ({nc*100//tot} %) susținute numai de cursurile tale, restul confirmate din surse externe.')

# 4. Întrebări scrise de altcineva
sectiune('4. Atlasul răspunde la întrebări pe care nu le-am scris eu')
Q = json.load(open(R/'verificare/intrebari-examen.json'))
raspunse, fara = [], []
for q in Q['intrebari']:
    c = P.get(q['pagina'])
    text = norm(' '.join([c['rezumat']] + [p['text'] for p in c['puncte']] + [i['i'] + ' ' + i['r'] for i in c['intrebari']])) if c else ''
    cuv = [w for w in norm(q['unde']).replace(',', ' ').split() if len(w) > 4]
    gasite = [w for w in cuv if w[:6] in text]
    (raspunse if c and len(gasite) >= max(1, len(cuv) // 2) else fara).append(q['id'])
pr = len(raspunse) * 100 / len(Q['intrebari'])
trecute.append(linie(pr >= 90, f'{len(raspunse)} din {len(Q["intrebari"])} întrebări ({pr:.0f} %) au răspuns în pagina indicată, verificat prin cuvintele-cheie ale răspunsului. Limita cerută: 90 %.' + (f' Fără răspuns: {", ".join(fara)}.' if fara else '')))
rap.append('- Întrebările vin din cazurile clinice ale lucrărilor practice și din tematica de fiziopatologie, scrise de cadrele didactice. Nu am primit o grilă de examen, deci setul este mic (30 de întrebări) și acoperă mai ales farmacologia și fiziopatologia.')

cap = ['# Verificările dinainte de livrare', '', f'Rulat automat cu `python3 verificare/verifica.py`. Rezultat: {sum(trecute)} din {len(trecute)} verificări trecute.']
open(R/'verificare/raport.md','w').write('\n'.join(cap + rap) + '\n')
print('\n'.join(cap + rap))
sys.exit(0 if all(trecute) else 1)
