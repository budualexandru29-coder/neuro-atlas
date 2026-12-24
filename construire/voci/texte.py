"""Textul rostit pentru fiecare pas din simulatoare.

Intrare: un JSON cu lista textelor de pe ecran (argumentul 1) și replici.txt. Ieșire: date/voce/texte.json,
{textul de pe ecran: [id, textul rostit]}. Ordinea din listă este ordinea înregistrării, deci textele cele mai folosite stau primele. id este amprenta textului rostit, deci o replică schimbată cere o înregistrare nouă.
"""
import hashlib, json, os, re, sys
AICI = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(AICI, '../../date/voce/texte.json')
REPLICI = dict(l.rstrip('\n').split('|', 1) for l in open(os.path.join(AICI, 'replici.txt')) if l.strip() and l[0] != '#')
AA = dict(Ala='alanina', Arg='arginina', Asn='asparagina', Asp='aspartatul', Cys='cisteina', Gln='glutamina', Glu='glutamatul', Gly='glicina', His='histidina', Ile='izoleucina', Leu='leucina',
          Lys='lizina', Met='metionina', Phe='fenilalanina', Pro='prolina', Ser='serina', Thr='treonina', Trp='triptofanul', Tyr='tirozina', Val='valina')
SEMNE = [('Na⁺/K⁺', 'de sodiu și potasiu'), ('Ca²⁺', 'calciul'), ('Na⁺', 'sodiul'), ('K⁺', 'potasiul'), ('Cl⁻', 'clorul'), ('H⁺', 'ionii de hidrogen'), ('AMPc', 'AMP ciclic'), ('GMPc', 'GMP ciclic'), ('LCR', 'lichidul cefalorahidian'),
         ('IP₃', 'IP3'), ('Aδ', 'A delta'), ('Aα', 'A alfa'), ('Aβ', 'A beta'), ('α', 'alfa '), ('β', 'beta '), ('γ', 'gama '), ('δ', 'delta '), ('μ', 'miu ')]

def rostit(t):
    if t in REPLICI: return REPLICI[t]
    if m := re.fullmatch(r'Se formează legături polare cu (.+)', t):
        L = [f'{AA[a]} {n}' for a, n in re.findall(r'([A-Z][a-z]{2})(\d+)', m[1])]
        return 'Se formează legături polare cu ' + (', '.join(L[:-1]) + ' și ' if len(L) > 1 else '') + L[-1] + '.'
    if m := re.fullmatch(r'(Cel puțin )?(\d+) aminoacizi îl ating și îl țin pe loc', t): return f"{m[1] or ''}{m[2]} {'de ' if int(m[2]) > 19 else ''}aminoacizi ating molecula și o țin pe loc. Cu cât se potrivește mai bine în buzunar, cu atât se leagă mai strâns."
    if m := re.fullmatch(r'Receptorul își schimbă forma: helixul 6 se depărtează cu ([\d,]+) Å', t): return f'Receptorul își schimbă forma. Capătul din celulă al helixului 6 se depărtează cu {m[1]} angstromi și face loc proteinei G.'
    if m := re.fullmatch(r'(.+): neuronii descarcă ritmic', t): return f'{m[1]}. Fiecare corp celular pe care îl vezi este un neuron, iar neuronii descarcă în ritmul lor.'
    if m := re.fullmatch(r'(.+) traversează fanta', t): return f'{m[1]} traversează fanta sinaptică prin difuziune, în mai puțin de o milisecundă.'
    if m := re.fullmatch(r'(.+) activează direct receptorii', t): return f'{m[1]} se leagă de receptori și îi activează direct, chiar dacă transmițătorul natural lipsește.'
    if m := re.fullmatch(r'(.+) ocupă receptorii: semnalul trece mai slab sau deloc', t): return f'{m[1]} ocupă receptorii fără să îi activeze. Transmițătorul este eliberat, dar semnalul trece mai slab sau deloc.'
    if m := re.fullmatch(r'(.+) blochează recaptarea: transmițătorul rămâne mai mult în fantă', t): return f'{m[1]} blochează transportorul. Transmițătorul nu mai este recaptat și rămâne mai mult în fantă.'
    if m := re.fullmatch(r'(.+) întărește efectul GABA: intră mai mult Cl⁻', t): return f'{m[1]} se leagă de receptorul GABA A în alt loc decât GABA și îi întărește efectul. Intră mai mult clor, iar neuronul este mai greu de excitat.'
    if m := re.fullmatch(r'(.+) închide canalele de calciu din terminație', t): return f'{m[1]} lucrează pe receptorii opioizi din terminație și închide canalele de calciu. Se eliberează mai puțină substanță P și mai puțin glutamat.'
    if m := re.fullmatch(r'Canalul se deschide, dar (.+) astupă porul', t): return f'Canalul se deschide, dar {m[1]} intră în por și îl astupă.'
    if m := re.fullmatch(r'(.+) ocupă locul, dar nu deschide canalul', t): return f'{m[1]} ocupă locul, dar nu deschide canalul. Este un antagonist competitiv.'
    if m := re.fullmatch(r'(.+) intră în buzunar', t): return f'{m[1]} intră în buzunarul de legare. Vezi aici atomii, așa cum au fost măsurați în structura reală.'
    if m := re.fullmatch(r'(.+) se leagă în buzunarul receptorului', t): return f'{m[1]} se leagă în buzunarul receptorului, printre helixurile lui.'
    for a, b in SEMNE: t = t.replace(a, b)
    t = re.sub(r'\s+', ' ', t.replace('GABA-A', 'GABA A')).strip(); return (t[0].upper() + t[1:] + '.').replace('..', '.')

if __name__ == '__main__':
    ecran = json.load(open(sys.argv[1])); D = {t: [hashlib.sha1((r := rostit(t)).encode()).hexdigest()[:10], r] for t in ecran}
    json.dump(D, open(OUT, 'w'), ensure_ascii=False, indent=0); fara = [k for k in REPLICI if k not in D]
    print(len(D), 'pași,', len({v[0] for v in D.values()}), 'replici,', sum(len(r) for r in {v[1] for v in D.values()}), 'caractere;', 'nefolosite:', fara)
