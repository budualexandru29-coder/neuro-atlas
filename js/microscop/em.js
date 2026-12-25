/* Sinapse reale din scoarța umană (setul public H01, microscopie electronică), extrase de construire/microscop/neuropil.py.
   Fișierul are pozițiile măsurate; aici fanta se lărgește până la cât are nevoie animația, iar zona activă se netezește. 1 unitate = 50 nm. */
import { THREE, V, MOBIL, pas, lin } from './baza.js';
import { VERS } from './molecule.js';
export const SURSA_EM = ['Shapson-Coe et al., Science 2024;384:eadk4858 (setul H01, scoarță temporală umană)', 'https://doi.org/10.1126/science.adk4858'];
const mem = new Map();
const aduce = n => { if (!mem.has(n)) mem.set(n, Promise.all([fetch(`date/em/${n}.json${VERS}`).then(r => r.json()), fetch(`date/em/${n}.bin${VERS}`).then(r => r.arrayBuffer())]).catch(e => { mem.delete(n); throw e; })); return mem.get(n); };
/* culori stinse, ca vecinii să rămână fundal; identitatea lor nu este dată în fișier */
const VEC = ['#55608c', '#6a5a8f', '#4c7384', '#7a6078', '#5a6f72', '#7d6a62', '#64689a', '#4f6a8e'];

/* yp: jumătatea fantei din scenă; raza: cât din jurul centrului se aplatizează */
export async function sinapsaReala(nume, yp, raza = 3) {
  const [d, buf] = await aduce(nume), nv = d.piese.reduce((s, p) => s + p.v, 0), Q = new Int16Array(buf, 0, nv * 3), I = new Uint16Array(buf, nv * 6), G = []; let v0 = 0, i0 = 0;
  for (const p of d.piese) { const P = new Float32Array(p.v * 3); for (let i = 0; i < P.length; i++) P[i] = Q[v0 + i] / 500; G.push({ tip: p.tip, P, I: I.subarray(i0, i0 + p.t * 3) }); v0 += p.v * 3; i0 += p.t * 3; }
  const [pre, post] = G;
  /* unde stă membrana reală în dreptul fantei */
  const nivel = (g, s) => { const y = []; for (let i = 0; i < g.P.length; i += 3) if (Math.hypot(g.P[i], g.P[i + 2]) < raza * .8 && Math.abs(g.P[i + 1]) < 2.2) y.push(g.P[i + 1] * s); y.sort((a, b) => a - b); return s * (y[Math.floor(y.length * .3)] ?? .2); };
  const ya = nivel(pre, 1), yb = nivel(post, -1), sus = yp - ya, jos = -yp - yb;
  const muta = (P, s) => { for (let i = 0; i < P.length; i += 3) { const r = Math.hypot(P[i], P[i + 2]); let y = P[i + 1]; if (s) { const mij = s > 0 ? ya : yb, k = (1 - pas(raza, raza * 1.7, r)) * (1 - pas(1, 2.6, Math.abs(y - mij))); y = lin(y, mij, k) + (s > 0 ? sus : jos); if (s > 0 ? y < yp && r < raza * 2.4 : y > -yp && r < raza * 2.4) y = lin(y, s * yp, 1 - pas(raza * 1.7, raza * 2.4, r)); } else y += lin(jos, sus, pas(-2.4, 2.4, y)); P[i + 1] = y; } };
  muta(pre.P, 1); muta(post.P, -1); const vec = G.slice(2); vec.forEach(g => muta(g.P, 0));
  const geo = g => { const x = new THREE.BufferGeometry(); x.setAttribute('position', new THREE.BufferAttribute(g.P, 3)); x.setIndex(new THREE.BufferAttribute(g.I, 1)); x.computeVertexNormals(); return x; };
  const gp = geo(pre), ds = new Float32Array(pre.P.length / 3); for (let i = 0; i < ds.length; i++) ds[i] = Math.max(.01, (34 - Math.hypot(pre.P[i * 3], pre.P[i * 3 + 1], pre.P[i * 3 + 2])) * .4); gp.setAttribute('ds', new THREE.BufferAttribute(ds, 1));
  /* toți vecinii într-o singură geometrie, cu culoarea pe vârf */
  const tv = vec.reduce((s, g) => s + g.P.length, 0), P = new Float32Array(tv), C = new Float32Array(tv), ix = new Uint32Array(vec.reduce((s, g) => s + g.I.length, 0)), k = new THREE.Color(); let a = 0, b = 0;
  vec.forEach((g, j) => { k.set(VEC[(j * 5 + (j >> 3)) % VEC.length]).offsetHSL(0, 0, ((j * .37) % 1 - .5) * .09); P.set(g.P, a); for (let i = 0; i < g.P.length; i += 3) k.toArray(C, a + i); for (let i = 0; i < g.I.length; i++) ix[b + i] = g.I[i] + a / 3; a += g.P.length; b += g.I.length; });
  const gv = new THREE.BufferGeometry(); gv.setAttribute('position', new THREE.BufferAttribute(P, 3)); gv.setAttribute('color', new THREE.BufferAttribute(C, 3)); gv.setIndex(new THREE.BufferAttribute(ix, 1)); gv.computeVertexNormals();
  const VP = []; for (let i = 0; i < d.vezicule.length; i += 3) VP.push(V(d.vezicule[i], d.vezicule[i + 1] + sus, d.vezicule[i + 2]));
  /* locuri pe o prelungire vecină, lângă marginea fantei: acolo stau transportorii gliali */
  const langa = (n, tinta = V(raza * 1.5, 0, 0), bun = (x, y, z) => z <= -.4) => { let best = null; vec.forEach((g, j) => { for (let i = 0; i < g.P.length; i += 3) { if (g.P[i + 2] < -5 || g.P[i] < raza || !bun(g.P[i], g.P[i + 1], g.P[i + 2])) continue; const x = Math.hypot(g.P[i] - tinta.x, g.P[i + 1] - tinta.y, g.P[i + 2] - tinta.z); if (!best || x < best.x) best = { x, j, p: V(g.P[i], g.P[i + 1], g.P[i + 2]) }; } }); const g = vec[best.j], L = []; let s = 0; for (let j = 0; j < best.j; j++) s += vec[j].P.length; const N = gv.attributes.normal, r = []; for (let i = 0; i < g.P.length; i += 3) { if (!bun(g.P[i], g.P[i + 1], g.P[i + 2])) continue; const p = V(g.P[i], g.P[i + 1], g.P[i + 2]); r.push([p.distanceTo(tinta), p, V(N.array[s + i], N.array[s + i + 1], N.array[s + i + 2])]); } r.sort((x, y) => x[0] - y[0]); for (const [, p, no] of r) if (L.every(q => q.p.distanceTo(p) > .75)) { L.push({ p, n: no }); if (L.length >= n) break; } return { locuri: L, de: s / 3, pana: (s + g.P.length) / 3 }; };
  const micro = async () => { const t = await new THREE.TextureLoader().loadAsync(`date/em/${nume}.jpg${VERS}`); t.colorSpace = THREE.SRGBColorSpace; const m = new THREE.Mesh(new THREE.PlaneGeometry(d.planimg.l, d.planimg.l), new THREE.MeshBasicMaterial({ map: t, side: THREE.DoubleSide })), x = V(...d.planimg.x), y = V(...d.planimg.y).negate(); m.quaternion.setFromRotationMatrix(new THREE.Matrix4().makeBasis(x, y, x.clone().cross(y))); return m; };
  return { pre: gp, post: geo(post), vecini: gv, VP, mito: { p: V(...d.mito.p).add(V(0, sus, 0)), r: d.mito.r }, langa, micro, centru: d.centru };
}
