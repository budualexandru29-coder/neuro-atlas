/* Celule reale și o felie reală de scoarță temporală umană (setul public H01), extrase de construire/microscop/celule.py.
   Pozițiile sunt în µm, față de corpul celulei sau față de mijlocul feliei; y duce spre pia. */
import { THREE, V, tub, uneste } from './baza.js';
import { VERS } from './molecule.js';
const mem = new Map(), una = (k, f) => { if (!mem.has(k)) mem.set(k, f().catch(e => { mem.delete(k); throw e; })); return mem.get(k); };
const cuprins = () => una('cuprins', () => fetch('date/em/celule.json' + VERS).then(r => r.json()));
const bin = n => fetch(`date/em/${n}.bin${VERS}`).then(r => { if (!r.ok) throw Error(n); return r.arrayBuffer(); });

/* {geo, lanturi: [{P, R, D}]}; geo are ds (µm pe drum, negativ pe dendrite) și spin (0 = trunchi, altfel 0..1, numărul spinului) */
export const celulaReala = nume => una(nume, async () => {
  const d = (await cuprins()).celule[nume], b = await bin('cel-' + nume), Q = new Int16Array(b, 0, d.v * 5), P = new Float32Array(d.v * 3), ds = new Float32Array(d.v), sp = new Float32Array(d.v);
  for (let i = 0; i < d.v; i++) { for (let k = 0; k < 3; k++) P[i * 3 + k] = Q[i * 5 + k] * d.sc; ds[i] = Q[i * 5 + 3] / 20 || .01; sp[i] = Q[i * 5 + 4] / 1000; }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setAttribute('ds', new THREE.BufferAttribute(ds, 1)); g.setAttribute('spin', new THREE.BufferAttribute(sp, 1)); g.setIndex(new THREE.BufferAttribute(new Uint16Array(b, d.v * 10, d.t * 3), 1)); g.computeVertexNormals();
  const T = new Int16Array(b, d.v * 10 + d.t * 6), L = []; let q = 0; for (const n of d.lan) { const o = { P: [], R: [], D: [] }; for (let i = 0; i < n; i++, q += 5) { o.P.push(V(T[q] / 10, T[q + 1] / 10, T[q + 2] / 10)); o.D.push(T[q + 3] / 10); o.R.push(T[q + 4] / 100); } L.push(o); }
  return { geo: g, lanturi: L, min: d.min, max: d.max };
});
/* felia: {some: [{p, tip, strat}], neuroni: [{tip, strat, corp, lanturi}], limite} */
export const felie = () => una('felie', async () => {
  const [{ felie: d }, a, b] = await Promise.all([cuprins(), bin('scoarta'), bin('arbori')]), A = new Int16Array(a), B = new Int16Array(b), some = []; for (let i = 0; i < A.length; i += 4) some.push({ p: V(A[i] / 10, A[i + 1] / 10, A[i + 2] / 10), tip: A[i + 3] & 15, strat: A[i + 3] >> 4 }); let q = 0;
  const neuroni = d.neuroni.map(n => ({ tip: n.tip, strat: n.strat, seg: n.seg, corp: V(...n.corp), lanturi: n.lan.map(k => { const o = { P: [], R: [] }; for (let i = 0; i < k; i++, q += 4) { o.P.push(V(B[q] / 10, B[q + 1] / 10, B[q + 2] / 10)); o.R.push(B[q + 3] / 100); } return o; }) }));
  return { some, neuroni, limite: d.limite, lat: d.lat, inalt: d.inalt };
});
/* arborele ca tuburi; ds, dacă este cerut, este drumul aproximat prin distanța de la corp */
export function geoArbore(n, { lat = 3, gros = 1, rmin = .3, de = null, ds = false } = {}) {
  const c = de || V(), o = n.corp || V(); return uneste(n.lanturi.map(l => { const P = l.P.map(p => p.clone().sub(c)); return tub(P, l.R.map(r => Math.max(rmin, r * gros)), lat, ds ? { ds: l.P.map((p, i) => -(l.D ? Math.abs(l.D[i]) : p.distanceTo(o)) - .01) } : {}, false); }));
}
