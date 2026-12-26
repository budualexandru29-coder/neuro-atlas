// Fiecare structură din catalog are o sursă și un nivel de precizie descrise în interfață. Fără ele, fișa ei nu se poate deschide.
import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';

const citeste = f => readFileSync(new URL('../' + f, import.meta.url), 'utf8');
const js = citeste('js/atlas.js'), {structuri} = JSON.parse(citeste('data/atlas.json'));
const chei = nume => new Set([...js.match(new RegExp(`const ${nume} = \\{([\\s\\S]*?)\\n\\};`))[1].matchAll(/(?:^|[\s,])([A-Z]): ['[]/g)].map(m => m[1]));

test('fiecare structură are sursa și precizia descrise', () => {
  const S = chei('SURSA'), P = chei('PRECIZIE');
  assert.deepEqual(structuri.filter(s => !S.has(s.src) || !P.has(s.fid)).map(s => s.id), []);
});
test('identificatorii sunt unici, iar perechile stânga și dreapta există amândouă', () => {
  const I = new Set(structuri.map(s => s.id)); assert.equal(I.size, structuri.length);
  assert.deepEqual([...I].filter(i => /-[sd]$/.test(i) && !/-(dextra-d|sinistra-s)$/.test(i) && !I.has(i.slice(0, -1) + (i.endsWith('s') ? 'd' : 's'))), []);
});
