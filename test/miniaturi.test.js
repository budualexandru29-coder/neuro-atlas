import test from 'node:test'; import assert from 'node:assert/strict'; import { readFileSync } from 'node:fs';
const F = f => readFileSync(new URL('../date/molecule/' + f, import.meta.url));
test('miniaturile de proteine: fișierul are exact lungimea din index, iar triunghiurile trimit la vârfuri existente', () => {
  const I = JSON.parse(F('miniaturi.json')), b = F('miniaturi.bin'), B = b.buffer.slice(b.byteOffset, b.byteOffset + b.length); let q = 0;
  for (const [k, { v, t }] of Object.entries(I)) { const A = new Int16Array(B, q, v * 5), T = new Uint16Array(B.slice(q + v * 10, q + v * 10 + t * 6)); assert.ok(Math.max(...T) < v, k); let u = 0; for (let i = 0; i < v; i++) { assert.ok(A[i * 5 + 3] >= 0 && A[i * 5 + 3] <= 1000, k); u += A[i * 5 + 3]; } assert.ok(u / v > 150 && u / v < 850, k + ' umbra ' + u / v); q += v * 10 + t * 6; q += (4 - q % 4) % 4; }
  assert.equal(q, B.byteLength);
});
test('receptorul AMPA din miniaturi iese din membrană spre exterior cu peste 100 Å', () => { const I = JSON.parse(F('miniaturi.json')), b = F('miniaturi.bin'), A = new Int16Array(b.buffer.slice(b.byteOffset, b.byteOffset + I.ampa.v * 10)); let m = 0, j = 0; for (let i = 0; i < I.ampa.v; i++) { m = Math.max(m, A[i * 5 + 1] / 20); j = Math.min(j, A[i * 5 + 1] / 20); } assert.ok(m > 100 && j > -60, `${m} ${j}`); });
