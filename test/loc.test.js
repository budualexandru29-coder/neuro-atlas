/* Din orice structură a modelului se ajunge doar la pagini care au ce arăta în ea. */
import test from 'node:test'; import assert from 'node:assert/strict'; import { readFileSync } from 'node:fs';
import { pagini, traseuLoc, intrare } from '../js/microscop/loc.js';
const citeste = f => JSON.parse(readFileSync(new URL('../' + f, import.meta.url)));
const S = citeste('data/atlas.json').structuri, PAG = citeste('date/pagini.json'), TEXTE = citeste('date/voce/texte.json');
/* țesutul primului nivel și grupurile de structuri în care există */
const ACOLO = { maduva: ['ms', 'mg'], cerebel: ['cbl'], hipocamp: ['hp', 'cxt'], cortex: ['cxf', 'cxp', 'cxt', 'cxo', 'cxi', 'cxl', 'cx'], os: ['sk', 'sv', 'so'], nerv: ['nc', 'pc', 'pb', 'pi', 'pl', 'ps', 'pr'], ventricul: ['ve'] };
test('fiecare pagină oferită există și are un traseu', () => { for (const s of S) for (const k of pagini(s)) { assert.ok(PAG[k], `${s.id}: ${k}`); assert.ok(traseuLoc(k, s)?.niveluri.length, `${s.id}: ${k}`); } });
test('primul nivel este țesutul structurii, nu al altei regiuni', () => { for (const s of S) for (const k of pagini(s)) { const [t, p] = traseuLoc(k, s).niveluri[0], g = t === 'tesut' && ACOLO[p.tip]; if (g) assert.ok(g.includes(s.g), `${s.id} (${s.g}), ${k}: ${p.tip}`); } });
test('din talamus nu se ajunge la măduva spinării', () => { const t = S.filter(s => s.g === 'th' && !/^lamina-/.test(s.id)); assert.ok(t.length > 20); for (const s of t) { const d = new Set(pagini(s).map(k => k.split('/')[0])); assert.equal(d.size, 5, s.id); for (const k of pagini(s)) assert.equal(traseuLoc(k, s).niveluri[0][1].nume, s.ro.replace(/ \(.*\)$/, ''), `${s.id}: ${k}`); } });
test('nucleii și scoarța au toate cele cinci discipline acolo unde există pagini', () => { for (const id of ['putamen-s', 'nucleus-caudatus-s', 'gyrus-precentralis-s', 'cornu-ammonis-regio-i-s']) assert.equal(new Set(pagini(S.find(s => s.id === id)).map(k => k.split('/')[0])).size, 5, id); });
test('textele rostite sunt întregi', () => { for (const [t, [id, r]] of Object.entries(TEXTE)) { assert.match(id, /^[0-9a-f]{10}$/); assert.ok(r.length > 5 && !/undefined|[⁺²⁻]/.test(r), t); } });
test('un întreg virtual oferă și paginile părților lui, iar traseul coboară în partea potrivită', () => {
  const parti = ['mesencephalon', 'nucleus-ruber-s', 'substantia-nigra-s'].map(i => S.find(s => s.id === i)), m = { id: 'mesencephalon-totum', virt: true, ro: 'Mezencefal', g: 'bs', fata: parti[0], parti };
  const P = pagini(m); assert.deepEqual(P.slice(0, pagini(parti[0]).length), pagini(parti[0])); assert.ok(P.includes('fiziopatologie/parkinson'));
  for (const k of P) { assert.ok(PAG[k], k); assert.ok(traseuLoc(k, m)?.niveluri.length, k); }
  assert.equal(traseuLoc('fiziologie/motor', m).niveluri[0][1].nume, 'Nucleu roșu');
});
test('masa de substanță albă, întreagă sau pe regiuni, coboară în substanța albă', () => { const w = S.filter(s => /massa-alba-[sd]$|^substantia-alba-hemispherii-cerebri-[sd]$/.test(s.id)); assert.equal(w.length, 50); for (const s of w) { const P = pagini(s); for (const k of ['histologie/glia', 'fiziologie/fibre', 'morfopatologie/sm']) assert.ok(P.includes(k), `${s.id}: ${k}`); for (const k of P) assert.equal(traseuLoc(k, s).niveluri[0][1].tip, 'alba', `${s.id}: ${k}`); } });
test('două discipline ale aceleiași structuri nu arată aceeași poveste', () => {
  const J = JSON.stringify, rau = new Set(); let n = 0, la = 0;
  for (const s of S) {
    const P = {}; for (const k of pagini(s)) P[k.split('/')[0]] ??= k; const D = Object.values(P);
    for (const a of D) for (const b of D) {
      if (a === b) continue; const A = traseuLoc(a, s).niveluri, B = traseuLoc(b, s).niveluri; if (J(A) === J(B)) rau.add(`${a} = ${b} (${s.id})`);
      A.forEach(x => { const y = B[intrare(b, B, A, x[0])]; n++; if (J(x) === J(y)) la++; });
    }
  }
  assert.deepEqual([...rau], []); assert.ok(la / n < .2, `${la} din ${n} schimbări ar lăsa aceeași scenă pe ecran`); console.log(`scenă neschimbată: ${la} din ${n}`);
});
