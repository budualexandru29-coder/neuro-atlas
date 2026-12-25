/* Fișierele binare ale microscopului corespund cu indexurile lor. */
import test from 'node:test'; import assert from 'node:assert/strict'; import { readFileSync } from 'node:fs';
const cale = f => new URL('../date/' + f, import.meta.url), json = f => JSON.parse(readFileSync(cale(f)));
test('suprafețele moleculare: un corp pentru fiecare lanț, aproape de atomii lui, cu indici valizi', () => {
  const I = json('molecule/supr/index.json'); for (const id of Object.keys(I).filter(k => !k.endsWith('-sit'))) {
    const M = json(`molecule/${id}.json`), b = readFileSync(cale(`molecule/supr/${id}.bin`)), B = b.buffer.slice(b.byteOffset, b.byteOffset + b.length); assert.equal(I[id].length, M.lanturi.length, id); let q = 0;
    I[id].forEach(([nv, nt], j) => { const A = new Int16Array(B, q, nv * 5), T = new Uint16Array(B, q + nv * 10, nt * 3), l = M.lanturi[j]; assert.ok(T.every(i => i < nv), id); for (let i = 0; i < nv; i += 97) { const k = A[i * 5 + 3]; assert.ok(k < l.nr.length); const d = Math.hypot(...[0, 1, 2].map(x => A[i * 5 + x] * .05 - l.ca[k * 3 + x] * .1)); assert.ok(d < 13, `${id} ${l.l}: ${d}`); } q += nv * 10 + nt * 6; q += (4 - q % 4) % 4; }); assert.equal(q, b.length, id); }
});
test('celulele din H01 au fișierele lor', () => { for (const n of Object.keys(json('em/celule.json').celule)) { let ok = false; for (const f of [`em/cel-${n}.bin`, `em/${n}.bin`]) try { ok ||= readFileSync(cale(f)).length > 1000; } catch { /* următorul nume */ } assert.ok(ok, n); } });
