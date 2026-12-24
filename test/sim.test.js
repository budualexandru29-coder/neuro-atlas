import test from 'node:test';
import assert from 'node:assert/strict';
import { simulateAxon, simulatePatch, restingGates } from '../sim/hh.js';
import { nernst, ghk } from '../sim/ghk.js';
import { simulateSynapse, mgUnblock } from '../sim/synapse.js';
import { hill, competitive, doseRatio, pToM } from '../sim/dose.js';
import { basalGanglia } from '../sim/basalGanglia.js';
const near = (x, y, tol, m) => assert.ok(Math.abs(x - y) <= tol, `${m ?? ''} obținut ${x}, așteptat ${y} ± ${tol}`);

test('HH: viteza de conducere 18,8 m/s la 18,5 °C, ±5%', (t) => {
  const v = simulateAxon().velocity, fine = simulateAxon({ dx: 0.01, dt: 0.001 }).velocity;
  t.diagnostic(`viteza ${v.toFixed(2)} m/s; rețea de două ori mai fină ${fine.toFixed(2)} m/s`);
  near(v, 18.8, 0.94); near(v, fine, 0.01 * fine, 'convergență');
});
test('HH: porțile în repaus', () => { const g = restingGates(); near(g.m, 0.0529, 5e-4); near(g.h, 0.5961, 5e-4); near(g.n, 0.3177, 5e-4); });
test('HH: totul sau nimic și bloc de Na+', () => {
  const pk = (I, b = 0) => Math.max(...simulatePatch({ stim: (t) => (t < 0.5 ? I : 0), naBlock: b }).v);
  assert.ok(pk(5) < 30); assert.ok(pk(30) > 80); near(pk(60), pk(30), 15); assert.ok(pk(30, 0.9) < 40);
  assert.equal(simulateAxon({ naBlock: 0.95 }).velocity, 0);
});
test('Nernst: factorul 61,5 mV pe decadă la 37 °C', () => {
  near(nernst(1, 10, 1), 61.54, 0.05); near(nernst(1, 4, 140), 61.54 * Math.log10(4 / 140), 0.05);
  near(nernst(2, 2.4, 0.0001), 30.77 * Math.log10(24000), 0.05); near(nernst(-1, 103, 4), -61.54 * Math.log10(103 / 4), 0.05);
});
test('GHK: se reduce la Nernst și rămâne între EK și ENa', () => {
  const out = { K: 4, Na: 142, Cl: 103 }, inn = { K: 140, Na: 14, Cl: 4 };
  near(ghk({ P: { K: 1, Na: 0, Cl: 0 }, out, inn }), nernst(1, 4, 140), 1e-9);
  const v = ghk({ P: { K: 1, Na: 0.04, Cl: 0.45 }, out, inn });
  assert.ok(v > nernst(1, 4, 140) && v < nernst(1, 142, 14));
});
test('Sinapsă: NMDA e lent și blocat de Mg2+', () => {
  const half = (r) => { const s = simulateSynapse({ receptor: r, tMax: 600 }), m = Math.max(...s.open), i = s.open.indexOf(m); return s.t[s.open.findIndex((x, j) => j > i && x < m / 2)] - s.t[i]; };
  near(half('AMPA'), Math.LN2 / 0.19, 0.05); near(half('NMDA'), Math.LN2 / 0.0066, 0.5);
  assert.ok(mgUnblock(-70) < 0.06 && mgUnblock(20) > 0.9);
});
test('Hill și Schild', () => {
  near(hill(1e-6, 1e-6), 0.5, 1e-12); near(competitive(1e-6 * doseRatio(9e-9, 1e-9), 1e-6, 9e-9, 1e-9), 0.5, 1e-12);
  near(Math.log10(doseRatio(pToM(8) * 99, pToM(8)) - 1), Math.log10(99), 1e-9); assert.ok(competitive(1, 1e-6, 9e-9, 1e-9) > 0.99);
});
test('Nuclei bazali: direcțiile Albin-DeLong', () => {
  const n = basalGanglia(), pd = basalGanglia({ da: 0.1 }), dbs = basalGanglia({ da: 0.1, stnDbs: 0.7 });
  assert.ok(pd.D1 < n.D1 && pd.D2 > n.D2 && pd.GPe < n.GPe && pd.STN > n.STN && pd.GPi > n.GPi && pd.Th < n.Th);
  assert.ok(dbs.Th > pd.Th);
});
