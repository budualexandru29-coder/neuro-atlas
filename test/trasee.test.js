import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { traseu, toate, FARA_SIT } from '../js/microscop/trasee.js';
const j = f => JSON.parse(readFileSync(new URL('../' + f, import.meta.url)));

test('fiecare pagină are un traseu de zoom', () => {
  assert.deepEqual(Object.keys(j('date/pagini.json')).filter(p => !traseu(p)), []);
});
test('moleculele din trasee există, iar cele cu nivelul de legare au ligand', () => {
  const vazute = new Set(toate().flatMap(p => [...traseu(p).niveluri.map(n => n[1].mol), ...(traseu(p).variante || []).map(v => v.par.receptor.mol)]).filter(Boolean));
  for (const m of vazute) { const d = j(`date/molecule/${m}.json`); if (!FARA_SIT.has(m)) assert.ok(d.liganzi.some(l => l.contacte.length), m); }
});
test('structurile din trasee există în modelul anatomic', () => {
  const at = j('data/atlas.json'), ids = new Set([...at.structuri, ...at.meta.arbore].map(s => s.id)), lipsa = new Set();
  for (const p of toate()) { const a = traseu(p).anat; for (const i of [...(a.ids || []), ...(a.trac || []), ...(a.context || []), ...(a.cadru || []), a.tinta, ...(a.etape || []).flatMap(e => e.ids)]) if (i && !ids.has(i) && !ids.has(i + '-s')) lipsa.add(i); }
  assert.deepEqual([...lipsa], []);
});
