/* Neuroni: morfologii reale (Allen Cell Types și colecția din date/morfologii) sau, unde lipsesc, arbori generați după dimensiuni publicate.
   Potențialul de acțiune este soluția ecuațiilor Hodgkin-Huxley (sim/hh.js), întârziată cu distanța față de corpul celular. */
import { simulatePatch } from '../../sim/hh.js';
import { THREE, V, CUL, MOBIL, mat, mesa, Multe, Particule, sfera, celula, organic, tub, curba, rol, uneste, muta, pas, clopot, lin, taie, sansa, intre, SUS, PRIV } from './baza.js';
import { VERS } from './molecule.js';
import { celulaReala, felie, geoArbore } from './celule.js';
import { SURSA_EM } from './em.js';

/* potențialul de acțiune ca textură 1D: 0 = repaus, 1 = vârf */
let vt = null; export const TPA = 12;
export const PA = () => vt ??= (() => { const s = simulatePatch({ T: 18.5, tMax: TPA, stim: t => t < .3 ? 45 : 0 }), n = 256, d = new Float32Array(n), mx = Math.max(...s.v); for (let i = 0; i < n; i++) d[i] = s.v[Math.floor(i / n * (s.v.length - 1))] / mx; const t = new THREE.DataTexture(d, n, 1, THREE.RedFormat, THREE.FloatType); t.minFilter = t.magFilter = THREE.NearestFilter; t.needsUpdate = true; return { tex: t, s, v: ms => ms < 0 || ms >= TPA ? 0 : d[Math.floor(ms / TPA * n)] }; })();

/* material care luminează unde ajunge impulsul. ds: µm de la corp (pozitiv pe axon, negativ pe dendrite) */
export function matImpuls(c, U, o = {}) {
  const m = mat(c, o), v = m.onBeforeCompile;
  m.onBeforeCompile = p => {
    v(p); Object.assign(p.uniforms, U, { pa: { value: PA().tex } });
    p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute float ds; attribute float spin; varying float vD,vS; uniform float umf;').replace('#include <begin_vertex>', '#include <begin_vertex>\n vD=ds; vS=spin; transformed+=normal*umf;');
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nvarying float vD,vS; uniform sampler2D pa; uniform float tm,va,vd,ep,lung,bol;')
      .replace('#include <clipping_planes_fragment>', '#include <clipping_planes_fragment>\n if(vS>0.&&vS<bol) discard;')
      .replace('#include <opaque_fragment>', `#include <opaque_fragment>
 float ms=tm-(vD>0.?vD/va:-vD/vd); float vm=ms<0.||ms>=${TPA.toFixed(1)}?0.:texture2D(pa,vec2(ms/${TPA.toFixed(1)},.5)).r;
 float ap=clamp(vm,0.,1.)*(vD>0.?1.:exp(vD/lung*1.6)); gl_FragColor.rgb=mix(gl_FragColor.rgb,vec3(1.,.72,.2)*1.25,ap*.92);
 float hy=clamp(-vm*8.,0.,1.)*.35; gl_FragColor.rgb=mix(gl_FragColor.rgb,vec3(.25,.45,1.),hy);
 if(vD<0.&&ep>0.){ float q=(-vD-lung*(1.-ep))/(lung*.16); gl_FragColor.rgb+=vec3(.1,.75,.9)*exp(-q*q)*.8*(1.-ep*.4); }`);
  };
  m.customProgramCacheKey = () => 'imp' + (m.opacity < 1); return m;
}
export const uImpuls = () => ({ tm: { value: -1 }, va: { value: 400 }, vd: { value: 260 }, ep: { value: 0 }, lung: { value: 400 }, bol: { value: 0 }, umf: { value: 0 } });

/* ---------- morfologii ---------- */
const mem = new Map(); let LISTA = null;
const lista = () => LISTA ??= fetch('date/morfologii/manifest.json' + VERS).then(r => r.ok ? r.json() : { fisiere: [] }).catch(() => ({ fisiere: [] }));
function dinSWC(txt) { const N = new Map(); for (const l of txt.split('\n')) { if (!l || l[0] === '#') continue; const [n, t, x, y, z, r, p] = l.trim().split(/[\s,]+/).map(Number); if (n) N.set(n, { t, p: V(x, y, z), r, par: p, c: [] }); } for (const [k, a] of N) N.get(a.par)?.c.push(k); return N; }
function aseaza(N, sus) {
  const s = [...N.values()].find(a => a.t === 1) || [...N.values()][0], c = s.p.clone(); for (const a of N.values()) a.p.sub(c);
  const d = V(); let k = 0; for (const a of N.values()) if (a.t === 4) { d.add(a.p); k++; } if (!k) for (const a of N.values()) if (a.t === 2) d.sub(a.p);
  if (sus && d.lengthSq() > 1) { const q = intre(V(d.x, d.y, 0).normalize(), SUS); for (const a of N.values()) a.p.applyQuaternion(q); }
  return N;
}
/* arbore generat: o listă de trunchiuri, fiecare cu direcție și reguli de ramificare */
function genereaza(T, s) {
  const N = new Map(), rnd = sansa(s); let id = 1; const nou = (t, p, r, par) => { N.set(id, { t, p, r, par, c: [] }); N.get(par)?.c.push(id); return id++; }; const rad = nou(1, V(), T.soma, -1);
  const crește = (par, t, d, L, r, niv, o) => { let p = N.get(par).p.clone(), k = par; const n = Math.max(3, Math.round(L / o.pasul)); for (let i = 0; i < n; i++) { d.add(V((rnd() - .5) * o.zig, (rnd() - .5) * o.zig + (o.urca || 0), (rnd() - .5) * o.zig * (o.plat ?? 1))).normalize(); if (o.plat !== undefined) d.z *= .6 + .4 * o.plat; p = p.clone().addScaledVector(d, L / n); k = nou(t, p, lin(r, r * o.sub, i / n), k); } if (niv > 0) { const m = o.ram || 2; for (let j = 0; j < m; j++) { const ax = o.plat === 0 ? V(0, 0, 1) : V(rnd() - .5, rnd() - .5, rnd() - .5).normalize(), e = d.clone().applyAxisAngle(ax, (j - (m - 1) / 2) * o.unghi * (.7 + rnd() * .6)); crește(k, t, e, L * o.sc * (.75 + rnd() * .5), r * o.sub, niv - 1, o); } } };
  for (const o of T.t) crește(rad, o.tip || 3, V(...o.d).normalize(), o.L, o.r, o.niv, { pasul: 8, zig: .35, sub: .68, sc: .8, unghi: .9, ...o }); return N;
}
const jur = (n, f, s = 3) => { const r = sansa(s); return Array.from({ length: n }, (_, i) => { const y = 1 - 2 * (i + .5) / n, a = i * 2.4 + r(); return f([Math.cos(a) * Math.sqrt(1 - y * y), y, Math.sin(a) * Math.sqrt(1 - y * y)], i); }); };
const AX = (L = 260, r = 1.1, d = [.05, -1, 0]) => ({ tip: 2, d, L, r, niv: 0, zig: .12, sub: .9 });
export const TIPURI = {
  piramidal: { em: 'piramidal', cheie: 'piramidal-l3', nume: 'Neuron piramidal', pir: 1, spini: 1, t: [{ tip: 4, d: [0, 1, 0], L: 160, r: 2.6, niv: 3, sc: .6, unghi: .7 }, ...[0, 1, 2, 3, 4].map(i => ({ d: [Math.cos(i * 1.26), -.35, Math.sin(i * 1.26)], L: 55, r: 1.4, niv: 2, sc: .9 })), AX(300)] },
  'piramidal-l2': { swc: 'date/allen/508421103.swc', nume: 'Neuron piramidal', real: 'Neuron piramidal uman din stratul 2, reconstruit de Allen Institute (celula 508421103)', pir: 1, spini: 1 },
  'piramidal-l5': { cheie: 'piramidal-l5', nume: 'Neuron piramidal din stratul V', pir: 1, spini: 1 },
  ca1: { cheie: 'ca1', nume: 'Neuron piramidal CA1', pir: 1, spini: 1 },
  'granular-dintat': { cheie: 'granular-dintat', nume: 'Neuron granular din girusul dințat', spini: 1 },
  interneuron: { swc: 'date/allen/571709783.swc', nume: 'Interneuron cu descărcare rapidă', real: 'Interneuron uman din girusul temporal mijlociu, reconstruit de Allen Institute (celula 571709783)' },
  purkinje: { cheie: 'purkinje', nume: 'Celulă Purkinje', soma: 13, spini: 1, t: [{ d: [-.12, 1, 0], L: 42, r: 3.6, niv: 7, plat: 0, unghi: 1.05, sc: .86, sub: .74, zig: .3, urca: .035, pasul: 9 }, { d: [.2, 1, 0], L: 50, r: 3.2, niv: 7, plat: 0, unghi: 1.1, sc: .85, sub: .74, zig: .3, urca: .035, pasul: 9 }, AX(300, 1.3)] },
  spinos: { cheie: 'spinos', nume: 'Neuron spinos mediu', soma: 7.5, spini: 1, t: [...jur(7, d => ({ d, L: 38, r: 1.3, niv: 3, sc: 1.15, unghi: .75, sub: .8 })), AX(200, .7)] },
  dopaminergic: { cheie: 'dopaminergic', nume: 'Neuron dopaminergic', soma: 12, t: [...jur(5, d => ({ d: [d[0], d[1] * .5 - .15, d[2]], L: 90, r: 2.2, niv: 2, sc: 1.2, unghi: .7, sub: .7 }), 5), AX(300, .9, [.5, .9, .1])] },
  motoneuron: { cheie: 'motoneuron', nume: 'Motoneuron α', soma: 24, t: [...jur(11, d => ({ d, L: 95, r: 4.4, niv: 3, sc: 1.05, unghi: .8, sub: .66 }), 8), AX(420, 4)] },
  granular: { cheie: 'granular', nume: 'Neuron granular', soma: 4, t: [...jur(4, d => ({ d: [d[0], d[1] - .1, d[2]], L: 16, r: .6, niv: 1, sc: .35, unghi: 1.2, ram: 3, pasul: 3 })), AX(130, .35, [0, 1, 0])] },
  proiectie: { cheie: 'proiectie', nume: 'Neuron de proiecție', soma: 10, spini: 0, t: [...jur(8, d => ({ d, L: 60, r: 1.9, niv: 3, sc: .95, unghi: .8, sub: .7 }), 12), AX(320, 1.2)] },
  pseudounipolar: { cheie: 'pseudounipolar', nume: 'Neuron pseudounipolar', soma: 24, t: [{ tip: 2, d: [.1, -1, 0], L: 90, r: 3, niv: 1, sc: 3.4, unghi: 2.7, sub: .85, zig: .1, plat: 0 }] },
  vegetativ: { cheie: 'vegetativ', nume: 'Neuron vegetativ multipolar', soma: 15, t: [...jur(8, d => ({ d, L: 34, r: 1.8, niv: 2, sc: .8, unghi: .9 }), 6), AX(280, .8)] },
};
/* celulă întreagă din microscopie electronică; axonul lipsește din segmentare și este continuat schematic de la baza corpului */
async function dinEM(T, tip) {
  const e = await celulaReala(T.em), N = new Map([[0, { t: 1, p: V(), r: 11, ds: 0, c: [] }]]); let k = 1, y0 = 0, y1 = 0, rx = 0, dmax = 0;
  for (const l of e.lanturi) for (let i = 1; i < l.P.length; i++) { const p = l.P[i], ds = l.D[i]; N.set(k++, { t: 3, p, r: l.R[i], ds, c: [] }); y0 = Math.min(y0, p.y); y1 = Math.max(y1, p.y); rx = Math.max(rx, Math.abs(p.x)); dmax = Math.max(dmax, ds); }
  const ax = curba([V(-1, -7, 0), V(-3, -34, 3), V(5, -90, 8), V(-4, -170, 2), V(3, -262, 6)], 44); let d = 0; ax.forEach((p, i) => { d += i ? p.distanceTo(ax[i - 1]) : 7; N.set(k++, { t: 2, p, r: i < 3 ? 1.6 - i * .3 : .75, ds: d, c: [] }); });
  const P = ax, D = P.map((p, i) => [...N.values()].filter(a => a.t === 2)[i].ds), axon = tub(P, P.map((_, i) => Math.max(.7, 1.9 - i * .3)), 7, { ds: D });
  return { N, T, tip, em: e, axon, real: 'Neuron piramidal uman din stratul III, reconstruit din microscopie electronică (setul H01, segmentul 2454238950); spinii se văd la forma lor reală', sursa: null, soma: N.get(0), rs: 11, id0: 0, y0, y1, rx, dmax };
}
export async function neuron(tip) {
  if (mem.has(tip)) return mem.get(tip); const T = TIPURI[tip] || TIPURI.piramidal;
  const f = T.em ? dinEM(T, tip).catch(() => (T.em = null, mem.delete(tip), neuron(tip))) : (async () => { let N = null, real = T.real, sursa = null; const cale = T.swc || await lista().then(l => { const x = l.fisiere?.find(x => x.cheie === T.cheie); if (x) { real = x.descriere; sursa = x; } return x && 'date/morfologii/' + x.fisier; }); if (cale) try { const r = await fetch(cale + VERS); if (r.ok) N = aseaza(dinSWC(await r.text()), true); } catch {} if (!N) { N = genereaza(T.t ? T : TIPURI.piramidal, 11); real = null; }
    let y0 = 0, y1 = 0, rx = 0, dmax = 0; const soma = [...N.entries()].find(([, a]) => a.t === 1); soma[1].ds = 0; const st = [soma[0]]; while (st.length) { const k = st.pop(), a = N.get(k); for (const c of a.c) { const b = N.get(c); b.ds = a.ds + a.p.distanceTo(b.p); st.push(c); if (b.t !== 2) dmax = Math.max(dmax, b.ds); } }
    for (const a of N.values()) { if (a.ds === undefined) { a.sters = true; continue; } y0 = Math.min(y0, a.p.y); y1 = Math.max(y1, a.p.y); rx = Math.max(rx, Math.abs(a.p.x)); }
    return { N, T, tip, real, sursa, soma: soma[1], rs: T.real ? Math.max(7, Math.min(16, soma[1].r)) : Math.max(4, Math.min(32, soma[1].r)), id0: soma[0], y0, y1, rx, dmax: dmax || 100 }; })();
  mem.set(tip, f); return f;
}
/* rotunjește colțurile unui lanț (Chaikin), pe loc */
function rotunjeste(P, R, D) { const p = [P[0]], r = [R[0]], d = [D[0]], e = P.length - 1; for (let i = 0; i < e; i++) for (const k of [.25, .75]) { if (!i && k < .5 || i === e - 1 && k > .5) continue; p.push(P[i].clone().lerp(P[i + 1], k)); r.push(lin(R[i], R[i + 1], k)); d.push(lin(D[i], D[i + 1], k)); } p.push(P[e]); r.push(R[e]); d.push(D[e]); P.splice(0, P.length, ...p); R.splice(0, R.length, ...r); D.splice(0, D.length, ...d); }
/* geometria arborelui, pe ramuri; pas = câte puncte se sar */
export function geoNeuron(n, { lat = 6, sari = 1, axon = true, rmin = .35, gros = 1 } = {}) {
  if (n.em) return lat > 4 ? n.em.geo.clone() : geoArbore({ lanturi: n.em.lanturi }, { lat, gros, rmin, ds: true });
  const L = [], st = n.soma.c.map(c => [n.id0, c]);
  while (st.length) {
    const [a, b] = st.pop(), P = [], R = [], D = []; let k = b; const A = n.N.get(a), ax = n.N.get(b).t === 2; if (ax && !axon) continue; const pune = x => { P.push(x.p); R.push(Math.max(rmin, x.r * gros)); D.push((ax ? 1 : -1) * Math.max(.01, x.ds)); };
    if (a === n.id0) { P.push(n.N.get(b).p.clone().setLength(Math.min(n.rs * .5, n.N.get(b).p.length() * .5))); R.push(Math.max(n.N.get(b).r * 1.7, 1)); D.push((ax ? 1 : -1) * .01); } else pune(A); let i = 0;
    for (;;) { const x = n.N.get(k); if (i++ % sari === 0 || x.c.length !== 1) pune(x); if (x.c.length !== 1) { x.c.forEach(c => st.push([k, c])); break; } k = x.c[0]; }
    if (P.length > 1) { if (lat > 4 && sari === 1 && n.N.size < 6000) rotunjeste(P, R, D); L.push(tub(P, R, lat, { ds: D }, sari < 3)); }
  }
  return uneste(L);
}

const SRC = { ss: ['Schikorski și Stevens, J Neurosci 1997;17:5858', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6573206'], hh: ['Hodgkin și Huxley, J Physiol 1952;117:500 (ecuațiile)', 'https://doi.org/10.1113/jphysiol.1952.sp004764'], allen: ['Allen Cell Types Database', 'https://celltypes.brain-map.org/'], arancibia: ['Arancibia-Cárcamo et al., eLife 2017;6:e23329', 'https://elifesciences.org/articles/23329'], braak: ['Braak et al., Acta Neuropathol 2006;112:389', 'https://doi.org/10.1007/s00401-006-0127-z'], braakpd: ['Braak et al., Cell Tissue Res 2004;318:121', 'https://pubmed.ncbi.nlm.nih.gov/15338272/'] };
export { SRC };

/* încadrarea celulei în scena ei; țesuturile o folosesc ca trecerea să fie continuă */
export const cadru = n => { const h = Math.max(n.y1 - n.y0, n.rx * 2), H = Math.min(h, 760); return { sc: 17 / H, cy: (n.y1 + n.y0) / 2 * (h > 760 ? .5 : 1) }; };
/* ---------- celula ---------- */
/* interiorul corpului celular, desenat schematic: nucleu tăiat cu nucleol, reticul (corpi Nissl), Golgi, mitocondrii, lizozomi */
function organite(R, n, rnd) {
  const g = new THREE.Group(), rn = R * .5, zt = R * .06, dop = n.tip === 'dopaminergic';
  g.add(mesa(celula(rn, .03, 1, 5, 4), mat(CUL.nucleu, { rim: .35, fr: 6 / R, fer: [0, 0, zt, rn * 1.2] })), mesa(celula(rn * .93, .02, 1, 6, 3), mat('#9c86f0', { rim: .1, fr: 12 / R, gran: 1.6, fer: [0, 0, zt, rn * 1.2] })), mesa(celula(rn * .3, .08, 2, 2, 3), mat('#ffc6ea', { em: .25, fr: 14 / R }), V(rn * .22, rn * .16, zt * .4)));
  const loc = (a, b, z = .55) => { const u = rnd() * 6.283, r = R * lin(a, b, rnd()); return V(Math.cos(u) * r, Math.sin(u) * r, -R * z * rnd() * .8 + R * .08); };
  /* corpi Nissl: cisterne paralele cu ribozomi */
  const N = []; for (let i = 0; i < 9; i++) { const p = loc(.62, .84, .3), q = intre(V(0, 0, 1), V(rnd() - .5, rnd() - .5, 1).normalize()), u = Math.atan2(p.y, p.x) + 1.57; for (let k = -2; k < 3; k++) { const L = curba([-1, -.4, .4, 1].map((x, j) => V(x * R * .15, k * R * .028 + Math.sin(x * 2 + i) * R * .015, 0).applyAxisAngle(V(0, 0, 1), u).applyQuaternion(q).add(p)), 8); N.push(tub(L, R * .0095, 5)); } } g.add(mesa(uneste(N), mat('#7f9bff', { rim: .3, fr: 30 / R })));
  const G = []; for (let i = 0; i < 3; i++) { const u = 1.1 + i * 1.9; for (let k = 0; k < 4; k++) { const r = R * (.6 + k * .032), z = R * .02; G.push(tub(curba([-.32, -.16, 0, .16, .32].map(a => V(Math.cos(u + a) * r, Math.sin(u + a) * r, z - Math.abs(a) * R * .12)), 12), [...Array(13)].map((_, j) => R * (j < 1 || j > 11 ? .024 : .011)), 6)); } } g.add(mesa(uneste(G), mat('#ffb454', { rim: .4 })));
  const mt = sfera(2); mt.scale(1, 2.6, 1); const M = new Multe(mt, mat(CUL.mito, { rim: .4, fr: 3 }), 46); for (let i = 0; i < 46; i++) M.pune(i, loc(.6, .88), R * (.03 + rnd() * .012), new THREE.Quaternion().setFromAxisAngle(V(rnd() - .5, rnd() - .5, rnd()).normalize(), rnd() * 6)); g.add(M);
  const ly = new Multe(sfera(2), mat(dop ? '#3a241a' : '#b7d36a', { rim: .25 }), dop ? 120 : 16); for (let i = 0; i < ly.count; i++) ly.pune(i, dop ? V((rnd() - .5) * R * 1.1, -R * (.45 + rnd() * .38), R * (.1 - rnd() * .5)) : loc(.6, .86), R * (.022 + rnd() * (dop ? .03 : .018))); g.add(ly); g.quaternion.copy(intre(V(0, 0, 1), PRIV));
  return g;
}
/* ce este în jur: pentru scoarță, neuronii și corpurile celulare reale din aceeași felie, la locul lor; în rest, celule de același fel */
async function vecinatate(n, tip, rnd, cu) {
  const g = new THREE.Group(), cn = new THREE.Color(), pc = (L, k) => { const m = new Multe(sfera(MOBIL || L.length > 1500 ? 1 : 2), mat('#fff', { rim: .3, fr: .3 }), L.length); L.forEach((a, i) => { m.pune(i, a.p, a.r); m.culoare(i, cn.set(a.c)); }); return m; };
  if (n.em) {
    const F = await felie(), eu = F.neuroni.find(x => x.seg === '2454238950'), o = eu.corp, L = F.neuroni.filter(x => x !== eu && Math.abs(x.corp.x - o.x) < 560 && Math.abs(x.corp.y - o.y) < 620).slice(0, 4), CS = ['', '#46508a', '#5a4a92', '#3f6890', '#3a7f80', '#6a55a8', '#50608f'];
    for (const s of [2, 3, 4, 5, 6]) { const q = L.filter(x => x.strat === s); if (q.length) g.add(mesa(uneste(q.map(x => geoArbore(x, { lat: 3, de: o, rmin: .45 }))), mat(CS[s], { rim: .15, gran: 0 }))); }
    const T = ['', '#5d549c', '#7d5478', '#5d549c', '#35705f', '#6d6040', '#724a54', '#73403e'], S = F.some.filter(a => Math.abs(a.p.x - o.x) < 430 && a.p.y - o.y > -380 && a.p.y - o.y < 640 && a.p.z < o.z - 30 && a.tip < 4).filter((_, i) => i % 9 === 0); g.add(pc(S.map(a => ({ p: a.p.clone().sub(o), r: a.tip < 4 ? (a.strat === 3 || a.strat === 5 ? 8 : 6.5) : 4, c: T[a.tip] })))); return g;
  }
  const H = Math.max(n.y1 - n.y0, 2 * n.rx), k = 3, ge = geoNeuron(n, { lat: 3, rmin: H / 1400, gros: 1.2, sari: Math.max(2, Math.round(n.N.size / (MOBIL ? 500 : 1100))) }), so = celula(n.rs * 1.1, .1, 1, 2, 2); so.setAttribute('ds', new THREE.BufferAttribute(new Float32Array(so.attributes.position.count), 1)); const m = new Multe(uneste([ge, so]), mat(new THREE.Color(cu).multiplyScalar(.42), { rim: .15, gran: 0 }), k); for (let i = 0; i < k; i++) { const a = i * 2.4 + 1; m.pune(i, V(Math.cos(a) * H * (.28 + .3 * rnd()), Math.sin(a) * H * (tip === 'purkinje' ? .05 : .4) * (.5 + rnd() * .5), -H * (.12 + .4 * i / k)), 1, new THREE.Quaternion().setFromAxisAngle(SUS, tip === 'purkinje' ? (rnd() - .5) * .3 : rnd() * 6)); } g.add(m);
  g.add(pc([...Array(46)].map(() => ({ p: V((rnd() - .5) * H * 1.7, (rnd() - .5) * H * 1.3 + (n.y0 + n.y1) / 2, -H * (.05 + rnd() * .55)), r: 4 + rnd() * 1.5, c: ['#3f8f78', '#93804e', '#96606c', '#6a62a0'][Math.floor(rnd() * 4)] })))); return g;
}
/* p: {neuron, boala:'tau'|'lewy'|'ischemie'|'descarcari'|null, text} */
export async function scenaNeuron(p) {
  const tip0 = p.neuron || 'piramidal', n = await neuron(tip0), g = new THREE.Group(), U = uImpuls(), rnd = sansa(21);
  const { sc, cy } = cadru(n), corp = new THREE.Group(); corp.scale.setScalar(sc); corp.position.y = -cy * sc; g.add(rol(corp, 'cel'));
  U.lung.value = n.dmax; U.vd.value = n.dmax / 1.2; U.va.value = Math.max(120, (-n.y0 + 200) / 1.4);
  const boala = p.boala, cu = boala === 'lewy' || n.tip === 'dopaminergic' ? '#c9b3a0' : CUL.neuron;
  const R = n.rs * 1.12, mn = matImpuls(cu, U, { rim: .5, fr: .8, gran: .8, ...(n.em ? { fer: [0, 1, 1.5, R * 1.02] } : {}) }); corp.add(mesa(geoNeuron(n, { lat: MOBIL ? 5 : 7, rmin: .55 / Math.max(.6, sc * 24), gros: 1.25 }), mn));
  /* corpul are o fereastră tăiată în față, prin care se văd organitele; la celula din microscopie electronică suprafața este cea reală */
  let ms = mn; if (!n.em) { const gs = celula(R, .1, 1.1, 3, 4); if (n.T.pir) { const q = gs.attributes.position; for (let i = 0; i < q.count; i++) { const y = q.getY(i) / R, k = 1 - .3 * y; q.setXYZ(i, q.getX(i) * k, q.getY(i) * (y > 0 ? 1.45 : 1), q.getZ(i) * k); } gs.computeVertexNormals(); }
    gs.setAttribute('ds', new THREE.BufferAttribute(new Float32Array(gs.attributes.position.count).fill(.01), 1)); ms = matImpuls(cu, U, { rim: .5, fr: 9 / R, gran: .8, fer: [0, 0, R * .22, R * 1.05] }); corp.add(mesa(gs, ms)); } else corp.add(mesa(n.axon, matImpuls(cu, U, { rim: .5 })));
  corp.add(organite(R, n, rnd)); const vec = await vecinatate(n, tip0, rnd, cu); corp.add(rol(vec, 'fond')); vec.userData.stins = .8;
  /* spini dendritici */
  const dn = [...n.N.values()].filter(a => a.t !== 1 && a.t !== 2 && !a.sters && a.ds > R * 2.2), et = []; let sp = null;
  const alege = dn.filter(a => a.p.z > -20 && Math.abs(a.ds - n.dmax * .42) < n.dmax * .16).sort((a, b) => b.p.x + b.p.z * .5 - a.p.x - a.p.z * .5)[0] || dn[0] || n.soma; const rs = Math.max(1.1, 13 / (sc * 340));
  if (n.T.spini && !n.em) { const k = MOBIL ? 1300 : 2600; sp = new Multe(uneste([tub([V(0, 0, 0), V(0, 1.1, 0)], .16, 5), muta(sfera(1), 0, 0, 0).scale(.38, .3, .38).translate(0, 1.25, 0)]), mat(cu, { rim: .5 }), k); for (let i = 0; i < k; i++) { const a = dn[Math.floor(rnd() * dn.length)], d = V(rnd() - .5, rnd() - .5, rnd() - .5).normalize(); sp.pune(i, a.p.clone().add(V((rnd() - .5) * 6, (rnd() - .5) * 6, (rnd() - .5) * 3)).lerp(a.p, .75), 1.15 * rs * (.7 + rnd() * .7), intre(SUS, d)); } corp.add(sp); }
  /* axonul aferent și butonul care duce la sinapsă */
  const s0 = alege.p.clone(), sus = s0.clone().add(V(0, alege.r + 1.4 * rs, 0)), U2 = uImpuls(); U2.va.value = 160; const af = curba([s0.clone().add(V(170, 120, 40)), s0.clone().add(V(90, 60, -10)), s0.clone().add(V(24, 26, 8)), sus.clone().add(V(0, 3.4 * rs, 0))], 60), da = af.map((_, i) => .01 + i / 60 * 200);
  const psu = n.tip === 'pseudounipolar'; if (!psu) corp.add(mesa(tub(af, af.map((_, i) => (i > 56 ? 1.2 : .75) * rs), 7, { ds: da }), matImpuls(CUL.axon, U2, { rim: .6 }))); corp.add(mesa(muta(celula(1, .08), 0, 0, 0), mat(CUL.presin, { rim: .8, em: .25 }), sus.clone().add(V(0, 2.4 * rs, 0)), V(2.1, 1.7, 2.1).multiplyScalar(rs)), mesa(sfera(2), mat(CUL.postsin, { rim: .6, em: .2 }), sus.clone().add(V(0, .1, 0)), rs * 1.05));
  if (!psu) { const alt = new Multe(sfera(1), mat(CUL.presin, { rim: .5 }), 60); for (let i = 0; i < 60; i++) { const a = dn[Math.floor(rnd() * dn.length)] || alege; alt.pune(i, a.p.clone().add(V(rnd() - .5, rnd() - .5, rnd() - .5).normalize().multiplyScalar(2.2 * rs)), rs * 1.1); } corp.add(alt); }
  /* mielina pe porțiunea de axon continuată schematic */
  const cap = [...n.N.values()].filter(a => a.t === 2 && !a.sters).sort((a, b) => b.ds - a.ds)[0]; let miel = null;
  if (cap && n.tip !== 'granular' && n.tip !== 'dopaminergic') { const d = cap.p.clone().normalize(), P = curba([cap.p, cap.p.clone().addScaledVector(d, 90).add(V(10, 0, 6)), cap.p.clone().addScaledVector(d, 230).add(V(-6, 0, 0))], 40); corp.add(mesa(tub(P, 1, 6, { ds: P.map((_, i) => cap.ds + i * 5.8) }), matImpuls(CUL.axon, U))); miel = new THREE.Group(); for (let k = 0; k < 4; k++) miel.add(mesa(tub(P.slice(2 + k * 10, 10 + k * 10), P.slice(2 + k * 10, 10 + k * 10).map((_, i, a) => 2.6 * Math.sin(Math.PI * (i + .8) / (a.length + .6)) ** .35), 9), mat(CUL.mielina, { op: .55, rim: .4 }))); corp.add(miel); et.push({ p: () => P[16].clone().multiplyScalar(sc).add(corp.position), text: 'Teacă de mielină', cls: 'sec', imp: 1, rol: 'axon' }); }
  /* leziuni */
  let lez = null;
  if (boala === 'tau') { const G = []; for (let i = 0; i < 26; i++) { const a = rnd() * 6.28, r = R * (.48 + rnd() * .3); G.push(tub(curba([V(Math.cos(a) * r, -R * .7, Math.sin(a) * r), V(Math.cos(a + .5) * r * 1.05, 0, Math.sin(a + .5) * r), V(Math.cos(a + 1) * r * .35, R * (1.1 + rnd() * .8), Math.sin(a + 1) * r * .35)], 14), R * .035, 5)); } lez = new THREE.Group(); lez.add(mesa(uneste(G), mat(CUL.tau, { em: .35, rim: .5 })));
    const pl = new THREE.Group(); pl.position.copy(V(-95, 30, 0)); const F = []; for (let i = 0; i < 150; i++) { const d = V(rnd() - .5, rnd() - .5, rnd() - .5).normalize(); F.push(tub([d.clone().multiplyScalar(4 + rnd() * 6), d.clone().multiplyScalar(16 + rnd() * 14).add(V(rnd() * 4, rnd() * 4, rnd() * 4))], .5, 4)); } pl.add(mesa(uneste(F), mat(CUL.placa, { rim: .4 })), mesa(celula(9, .25, 2, 2), mat('#ffcf6b', { em: .25 }))); for (let i = 0; i < 5; i++) { const m = microglie(20 + i); m.scale.setScalar(.62); m.position.copy(V(Math.cos(i * 1.26), Math.sin(i * 1.26), .3).multiplyScalar(44)); pl.add(m); } corp.add(pl); lez.userData.pl = pl; corp.add(lez);
    et.push({ p: S => S.boala > .1 ? pl.position.clone().add(V(0, 34, 0)).multiplyScalar(sc).add(corp.position) : null, text: 'Placă de amiloid β, cu microglii', cls: 'av', imp: 6, rol: 'cel' }, { p: S => S.boala > .25 ? V(R * 1.2, R * .5, 0).multiplyScalar(sc).add(corp.position) : null, text: 'Ghem neurofibrilar de tau', cls: 'av', imp: 6, rol: 'cel' }); }
  if (boala === 'lewy') { lez = new THREE.Group(); lez.add(mesa(sfera(3), mat(CUL.lew, { em: .3, rim: .4 }), V(R * .42, -R * .35, R * .35), R * .27), mesa(sfera(3), mat('#f3b4cf', { op: .25, rim: .8 }), V(R * .42, -R * .35, R * .35), R * .38)); corp.add(lez); et.push({ p: S => S.boala > .1 ? V(R * .7, -R * .7, R * .4).multiplyScalar(sc).add(corp.position) : null, text: 'Corp Lewy, cu α-sinucleină', cls: 'av', imp: 6, rol: 'cel' }); }
  et.push({ p: () => V(-R * 1.1, 0, 0).multiplyScalar(sc).add(corp.position), text: 'Corp celular, cu nucleu', cls: 'acc', imp: 4, rol: 'soma' }, { p: () => sus.clone().multiplyScalar(sc).add(corp.position), text: psu ? 'Membrana în care coborâm' : 'Sinapsa în care coborâm', cls: 'cy', imp: 3, rol: 'sin' });
  const vf = dn.length ? dn.reduce((a, b) => (b.p.y > a.p.y ? b : a)).p : V(0, R * 2, 0); et.push({ p: () => vf.clone().multiplyScalar(sc).add(corp.position), text: psu ? 'Un singur axon, care se desparte în T' : n.T.spini ? 'Dendrite cu spini' : 'Dendrite', cls: 'acc', imp: 4, rol: psu ? 'axon' : 'sin' }, { p: () => V(0, -R * 2.6, 0).multiplyScalar(sc).add(corp.position), text: psu ? 'Spre periferie și măduvă' : 'Segmentul inițial al axonului', cls: 'av', imp: 3, rol: psu ? 'axon' : 'start' });
  return { grup: g, tinta: sus.clone().multiplyScalar(sc).add(corp.position), raport: .035, durata: 9, scara: 10 / sc, unit: 'µm', titlu: n.T.nume, trasa: true, U, erou: 'cel', intro: boala ? null : psu ? 'Un neuron cu un singur axon, care se desparte în două.' : 'Dendritele primesc, corpul adună, axonul trimite.', focus: f => boala === 'tau' || boala === 'lewy' ? 'cel' : psu ? (f < .32 ? 'cel' : f < .55 ? 'cel axon' : 'cel soma') : f < .2 ? 'cel sin' : f < .32 ? 'cel soma' : f < .42 ? 'cel start' : f < .75 ? 'cel axon' : 'cel soma',
    nota: (n.real ? n.real + '. ' : 'Morfologia este generată după dimensiuni publicate, nu este o celulă reconstruită. ') + (n.em ? 'Neuronii și corpurile celulare din jur sunt vecinii lui reali, din aceeași felie. Axonul, butonii și organitele sunt adăugate schematic. ' : 'Prelungirile sunt puțin îngroșate, ca să se vadă. Spinii, butonii, organitele și continuarea axonului sunt schematici. ') + 'Impulsul este soluția Hodgkin-Huxley pentru axonul gigant de calmar, încetinită pentru ochi.',
    surse: [SRC.hh, ...(n.em ? [SURSA_EM] : n.T.real ? [SRC.allen] : n.sursa ? [[`${n.sursa.articol.slice(0, 160)}${n.sursa.articol.length > 160 ? '…' : ''} ${n.sursa.sursa}. ${n.sursa.licenta.split(/[.:(]/)[0].length > 12 ? n.sursa.licenta.split(/[:(]/)[0] : n.sursa.licenta.slice(0, 60)}`, n.sursa.url]] : [])],
    faze: boala === 'descarcari' ? [[0, 'Neuronul primește excitație peste măsură'], [.2, 'Descarcă în salve, sincron cu vecinii'], [.8, 'Potasiul crește în afara celulei și ține excitația']] : psu ? [[0, 'Receptorii din periferie pornesc impulsul'], [.32, 'Impulsul vine pe ramura periferică până la bifurcația în T'], [.55, 'Trece mai departe pe ramura centrală, spre măduvă; corpul celular nu primește sinapse']] : [[0, 'Sinapsele depolarizează dendritele'], [.2, 'Potențialele postsinaptice se adună la corpul celular'], [.32, 'La segmentul inițial se atinge pragul: pornește potențialul de acțiune'], [.42, 'Impulsul coboară pe axon și urcă, mai slab, în dendrite'], [.75, 'Urmează hiperpolarizarea și revenirea la repaus']],
    etichete: () => et, ms: f => (f - .34) * TPA * 1.55,
    pas(f, t, S) {
      const b = S.boala; U2.tm.value = f * 12 - .4; U.ep.value = f < .34 ? taie(f / .32) : 0;
      if (boala === 'descarcari') { const q = (f * 9 / 1.1) % 1; U.tm.value = lin(0, 7, S.med * (p.med ? 1 : 0) > .5 ? (f > .3 ? f * 1.4 : -1) : q); U.ep.value = 0; } else U.tm.value = boala === 'lewy' && b > .92 ? -1 : (f - .34) * TPA * 1.55;
      if (sp) sp.count = Math.round((MOBIL ? 1300 : 2600) * (boala === 'tau' ? 1 - .75 * b : 1));
      if (lez) { lez.children[0].scale.setScalar(boala === 'lewy' ? R * .27 * pas(0, .7, b) + .001 : 1); if (lez.children[1]) lez.children[1].scale.setScalar(R * .38 * pas(0, .7, b) + .001); if (boala === 'tau') { lez.children[0].visible = b > .15; lez.children[0].material.emissiveIntensity = .2 + .4 * b; lez.children[0].scale.set(.7 + .3 * b, .5 + .5 * b, .7 + .3 * b); lez.userData.pl.visible = b > .04; lez.userData.pl.scale.setScalar(pas(0, .8, b) + .01); } }
      U.bol.value = boala === 'tau' ? .7 * b : 0; U.umf.value = (n.em ? 1.1 : .7) * (17 / 760 / sc) * clopot(.4, .5, .72, .8, f);
    } , ceata: 5,
    /* întâi dendritele cu sinapsele lor, apoi corpul, apoi celula întreagă */
    vedere: f => boala === 'tau' ? (f < .3 ? [0, V(-.8, .2, 0).add(corp.position), 1.5] : f < .5 ? [0, corp.position, 4.2] : [0, V(), 1]) : f < .2 ? [0, sus.clone().multiplyScalar(sc * .72).add(corp.position), 2.4] : f < .42 ? [0, corp.position, Math.min(11, 2.6 / (R * sc))] : f < .75 ? [0, V(), 1.12] : [0, corp.position, 2.2] };
}
/* ---------- glie ---------- */
/* celule gliale reale; grupul se umple când sosește fișierul. Unitatea este µm */
const adusa = (nume, cul) => { const g = new THREE.Group(); g.gata = celulaReala(nume).then(e => { g.add(mesa(e.geo.clone(), mat(cul, { rim: .45, fr: 1.6 }))); return g; }).catch(() => g); return g; };
const rot = (g, s) => { g.rotation.set(s * 1.7 % 6.28, s * 2.9 % 6.28, 0); return g; };
export const microglie = (s = 1) => rot(adusa('microglie-mic', CUL.micro), s);
export const astrocit = (s = 1) => rot(adusa('astrocit-mic', CUL.astro), s);
/* internod: foițe concentrice de mielină în jurul axonului, cu buclele paranodale sprijinite pe axolemă. felie = unghiul decupat, ca să se vadă foițele */
export function internod(P, ra, rm, { foite = 7, felie = 0, lat = 22, spre = 0 } = {}) {
  const n = P.length, L = [], col = [], t = V(), u = V(), b = V(), c1 = new THREE.Color('#fff3da'), c2 = new THREE.Color('#a98f66');
  for (let k = 0; k < foite; k++) {
    const r1 = lin(ra * 1.12, rm, k / foite), r2 = lin(ra * 1.12, rm, (k + .72) / foite), a = (foite - 1 - k) / foite * .11, m = felie ? Math.round(lat * (1 - felie / 6.283)) : lat, pos = [], ix = [], cc = [], q = m + 1, coada = x => Math.min(1, Math.max(0, Math.min(x - a, 1 - a - x)) * 11) ** .5;
    for (let i = 0; i < n; i++) { const x = i / (n - 1), w = coada(x), da = x < a || x > 1 - a; t.subVectors(P[Math.min(n - 1, i + 1)], P[Math.max(0, i - 1)]).normalize(); u.set(0, 1, 0).addScaledVector(t, -t.y).normalize(); b.crossVectors(t, u); for (const [r, c] of [[r1, c2], [r2, c1]]) for (let j = 0; j <= m; j++) { const g = spre + felie / 2 + j / m * (6.283 - felie), rr = da ? ra * 1.02 : lin(ra * 1.06, r, w); pos.push(P[i].x + (u.x * Math.cos(g) + b.x * Math.sin(g)) * rr, P[i].y + (u.y * Math.cos(g) + b.y * Math.sin(g)) * rr, P[i].z + (u.z * Math.cos(g) + b.z * Math.sin(g)) * rr); c.toArray(cc, cc.length); } }
    for (let i = 0; i < n - 1; i++) for (const s of [0, 1]) { const o = i * 2 * q + s * q, e = o + 2 * q; if (s || k === 0 || felie) for (let j = 0; j < m; j++) s ? ix.push(o + j, o + j + 1, e + j, o + j + 1, e + j + 1, e + j) : ix.push(o + j, e + j, o + j + 1, o + j + 1, e + j, e + j + 1); if (felie && !s) for (const j of [0, m]) { const z = j ? [o + j, e + j, o + j + q, o + j + q, e + j, e + j + q] : [o + j, o + j + q, e + j, o + j + q, e + j + q, e + j]; ix.push(...z); } }
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute('color', new THREE.Float32BufferAttribute(cc, 3)); g.setIndex(ix); L.push(g);
  }
  const g = uneste(L); g.computeVertexNormals(); return g;
}
export const matMielina = (o = {}) => mat('#ffffff', { varf: true, fata: true, rim: .3, gran: .6, ...o });
/* fundal comun pentru scenele de sub țesut: neuriți vecini, estompați */
export function neuropil(n, s, { lat = 13, z0 = -4, z1 = -13, dir = null, r = .16, cul = ['#3b4576', '#4a3f70', '#35596b', '#574a60'] } = {}) {
  const g = new THREE.Group(), rnd = sansa(s), L = cul.map(() => []); for (let i = 0; i < n; i++) { const z = lin(z0, z1, rnd()), c = V((rnd() - .5) * 2 * lat, (rnd() - .5) * 2 * lat, z), d = dir ? V(dir[0] + (rnd() - .5) * .3, dir[1] + (rnd() - .5) * .3, (rnd() - .5) * .2).normalize() : V(rnd() - .5, rnd() - .5, (rnd() - .5) * .3).normalize(), w = () => V(rnd() - .5, rnd() - .5, rnd() - .5).multiplyScalar(dir ? .8 : 3); const P = curba([-1.5, -.7, 0, .7, 1.5].map(x => { const v = c.clone().addScaledVector(d, x * lat).add(w()); v.z = Math.min(v.z, z0 + .4); return v; }), 34), q = r * (.5 + rnd() * 1.6); L[i % cul.length].push(tub(P, P.map((_, j) => q * (1 + (dir ? .06 * Math.sin(j * .4) : (rnd() < .12 ? 1.1 : 0) + .15 * Math.sin(j)))), 6)); }
  L.forEach((x, i) => x.length && g.add(mesa(uneste(x), mat(cul[i], { rim: .3, fr: 2 })))); return g;
}
export async function scenaGlie(p) {
  const g = new THREE.Group(), rnd = sansa(5), U = uImpuls(), k = .11, et = []; U.va.value = 9;
  /* astrocitul real și capilarul pe care îl îmbracă; axul capilarului este cel al picioarelor perivasculare din reconstrucție */
  const as = new THREE.Group(), ea = await celulaReala('astrocit-vas'); as.scale.setScalar(k); as.position.set(-4.6, -.4, 0); as.add(mesa(ea.geo.clone(), mat(CUL.astro, { rim: .45, fr: 1.2 }))); g.add(rol(as, 'as'));
  const K = [V(-26, -110, 6), V(4, -44, 0), V(30, 9, -7), V(48, 37, -16), V(66, 66, -26), V(110, 128, -38)].map(a => a.multiplyScalar(k).add(as.position)), cv = new THREE.CatmullRomCurve3(K), cp = cv.getPoints(90);
  g.add(rol(mesa(tub(cp, .42, 22, {}, false), mat('#e2857c', { rim: .3, fr: 2, fata: true, capac: .7, op: .5 })), 'as cap')); const he = new Multe(sfera(2).scale(1, .35, 1), mat(CUL.sange, { rim: .3 }), 34); g.add(rol(he, 'as cap'));
  const eN = new Multe(sfera(2).scale(.5, 1.6, .3), mat('#a8433e', { rim: .3 }), 3); [.2, .52, .8].forEach((u, i) => { const t = cv.getTangent(u), n = V(0, 0, 1).cross(t).normalize(); eN.pune(i, cv.getPoint(u).addScaledVector(n, i % 2 ? .38 : -.38), .34, intre(SUS, t)); }); g.add(rol(eN, 'as cap'));
  /* oligodendrocitul real; prelungirile spre teci și mielina sunt desenate */
  const ol = adusa('oligodendrocit', CUL.oligo), O = V(6.2, -3, .6); ol.scale.setScalar(k * 1.15); ol.position.copy(O); ol.rotation.z = .5; g.add(rol(ol, 'ol')); const M = [], N2 = [], teci = [], mm = matMielina();
  [[-1.2, .9], [1.3, -5.6], [-.7, -8.2], [1.1, 4.2], [-2.4, -2.2]].forEach(([z, y], q) => { const P = curba([V(-1.5, y - 1.8, z - 1), V(2.6, y - .5, z), V(7, y + .3, z), V(16, y + 1.4, z - .6)], 80); N2.push(tub(P, .17, 9, { ds: P.map((_, i) => .01 + i * .19) })); for (const [a, b] of [[3, 25], [27, 51], [53, 79]]) { const Q = P.slice(a, b), t = mesa(internod(Q, .17, .37, { foite: MOBIL ? 4 : 6, felie: a === 27 && q < 2 ? 1.7 : 0, spre: 1.1, lat: 16 }), mm.clone()); t.material.onBeforeCompile = mm.onBeforeCompile; t.material.customProgramCacheKey = mm.customProgramCacheKey; t.material.userData = { u: mm.userData.u }; teci.push(t); g.add(rol(t, 'ol miel erou')); if (a === 27 && q !== 4) { const e = P[38], m = O.clone().lerp(e, .5).add(V((rnd() - .5) * 1.2, 0, .5)); M.push(tub(curba([O, m, e.clone().add(V(0, y > O.y ? -.36 : .36, .1))], 20), [...Array(21)].map((_, i) => .1 - .05 * Math.sin(Math.PI * i / 20) + (i > 17 ? .07 : 0)), 7)); } } });
  const ax = mesa(uneste(N2), matImpuls(CUL.axon, U)); g.add(rol(ax, 'ol ax erou'), rol(mesa(uneste(M), mat(CUL.oligo, { rim: .4, fr: 4 })), 'ol'));
  const mi = new THREE.Group(), mir = adusa('microglie', CUL.micro); mir.position.set(8, -6, 6).multiplyScalar(1); mi.add(mir); mi.scale.setScalar(k * 1.1); g.add(rol(mi, 'mi')); await Promise.all([ol.gata, mir.gata]);
  const Pt = V(7, 1.2, -1.2); et.push({ p: () => as.position, text: 'Astrocit', cls: 'vd', imp: 3, rol: 'as' }, { p: () => cv.getPoint(.62).add(V(.6, -.3, .5)), text: 'Picior perivascular', cls: 'vd', imp: 2, rol: 'as' }, { p: () => cv.getPoint(.86), text: 'Capilar', cls: 'ro', imp: 1, rol: 'cap as' }, { p: () => O, text: 'Oligodendrocit', cls: 'av', imp: 3, rol: 'ol' }, { p: () => Pt, text: 'Mielină', cls: 'sec', imp: 2, rol: 'miel ol' }, { p: () => mi.position, text: 'Microglie', cls: 'ro', imp: 3, rol: 'mi' });
  const dem = p.boala === 'demiel', lim = []; if (dem) for (let i = 0; i < 12; i++) { const l = new THREE.Group(); l.add(mesa(celula(.38, .12, 2.4, i, 3), mat('#7fa8ff', { rim: .4, fr: 6, fer: [0, 0, .04, .5] })), mesa(celula(.29, .06, 2, i + 4, 2), mat('#3f55b8', { rim: .2, fr: 8 }))); lim.push(l); g.add(rol(l, 'lim')); }
  return { grup: g, tinta: Pt, raport: .06, durata: 10, scara: 10 / k, unit: 'µm', ceata: 7, titlu: 'Celulele gliale', intro: dem ? null : 'Trei ajutoare ale neuronului: unul hrănește, unul izolează, unul apără.', focus: f => dem ? (f < .25 ? 'lim cap' : f < .55 ? 'mi miel lim' : f < .8 ? 'miel ax' : 'ax as') : f < .3 ? 'as' : f < .6 ? 'ol' : 'mi', nota: 'Astrocitul, microglia și oligodendrocitul sunt celule umane reale, reconstruite din microscopie electronică (setul H01) și aduse una lângă alta la aceeași scară; în set, eticheta microgliei cuprinde și precursorii de oligodendrocit. Capilarul, tecile de mielină și prelungirile spre ele sunt desenate, iar numărul de axoni pe oligodendrocit este redus.', surse: [SURSA_EM, SRC.arancibia],
    faze: dem ? [[0, 'Limfocitele trec din capilar în țesut'], [.25, 'Microgliile și macrofagele atacă mielina'], [.55, 'Teaca se subțiază, iar impulsul încetinește'], [.8, 'Rămân axoni descoperiți și astrocite cicatriciale']] : [[0, 'Astrocitul înconjoară capilarul cu picioarele perivasculare'], [.3, 'Oligodendrocitul învelește mai mulți axoni'], [.6, 'Microglia își mișcă prelungirile și supraveghează țesutul']], etichete: () => et,
    vedere: f => dem ? null : f < .3 ? [0, V(-2.4, 1.4, 0), 1.45] : f < .6 ? [0, V(6.4, -2.4, 0), 1.6] : [0, V(1.2, -4.4, 2), 1.9],
    pas(f, t, S) { const b = dem ? S.boala : 0; mi.position.set(1.6 + Math.sin(t * .3) * .4 + b * 3.4, -5 + b * 4.4 * pas(.2, .5, f), 2.4); mi.rotation.z = Math.sin(t * .5) * .15; U.tm.value = (f * 3 % 1) * 5 - .5; U.va.value = 9 * (1 - .7 * b); for (let i = 0; i < 34; i++) { const u = (t * .04 + i / 34) % 1, q = cv.getPoint(u); he.pune(i, q, .34, intre(SUS, cv.getTangent(u)).multiply(new THREE.Quaternion().setFromAxisAngle(V(1, 0, 0), .5 + i % 3 * .3))); } teci.forEach((x, i) => { const d = b * pas(.2 + (i % 5) * .08, .6 + (i % 5) * .08, f); x.material.userData.gol = d; x.visible = d < .96; x.material.color.setHSL(.1, .1 + d * .3, 1 - d * .45); if (d > .02) { x.material.transparent = true; x.material.opacity = 1 - d; } }); lim.forEach((l, i) => { const u = pas(i * .03, .3 + i * .04, f); l.position.copy(cv.getPoint(.3 + i * .045)).lerp(V(2 + (i % 4) * 2.4, 1.6 - (i % 3) * 3.4, .9 + i % 2), u); l.visible = b > .05; }); } };
}

/* ---------- axonul mielinizat, conducerea saltatorie ---------- */
export async function scenaAxon(p) {
  const g = new THREE.Group(), n = 7, per = 3.6, x0 = -(n - 1) / 2 * per, et = [], dem = p.boala === 'demiel', prez = p.sistem === 'snp';
  const lung = 26, ax = new THREE.CylinderGeometry(.42, .42, lung, 28, 160, true).rotateZ(Math.PI / 2), q = ax.attributes.position, ds = new Float32Array(q.count); const V0 = new Float32Array(n + 2);
  /* axonul se subțiază la nod, ca în microscopie */
  for (let i = 0; i < q.count; i++) { const u = (q.getX(i) - x0) / per, d = Math.abs(u - Math.round(u)) * per, s = lin(.74, 1, pas(.1, .42, d)); q.setY(i, q.getY(i) * s); q.setZ(i, q.getZ(i) * s); } ax.computeVertexNormals();
  const col = new Float32Array(q.count * 3).fill(1); ax.setAttribute('color', new THREE.BufferAttribute(col, 3)); for (let i = 0; i < q.count; i++) ds[i] = q.getX(i); g.position.y = 1.6; const ma = mat('#ffffff', { rim: .4, varf: true, em: 0, fr: 2 }); g.add(rol(mesa(ax, ma), 'ax'));
  const teci = [], mm = matMielina({ fr: 1.4 }); for (let i = -1; i < n; i++) { const a = x0 + i * per + .16, b = a + per - .32, P = [...Array(37)].map((_, j) => V(lin(a, b, j / 36), 0, 0)), t = new THREE.Group(), tai = i === 2 || i === 0 || i === 5; t.add(mesa(internod(P, .42, 1.04, { foite: MOBIL ? 7 : 10, felie: tai ? 2 : 0, spre: 1.15, lat: 40 }), mm));
    if (prez) { /* citoplasma și nucleul celulei Schwann, în afara mielinei, cu lama bazală */ const e = i % 2 ? .9 : -.7, w = P.slice(8, 29), Y = w.map((v, j) => V(v.x, 1.0 * Math.cos(e) + .02, 1.0 * Math.sin(e))); t.add(mesa(tub(Y, w.map((_, j) => .06 + .2 * Math.sin(Math.PI * j / 20) ** 2), 10), mat('#8f7bd8', { rim: .5, fr: 2.4 })), mesa(sfera(3), mat('#5a43b8', { rim: .3, fr: 5 }), Y[10].clone().multiply(V(1, 1.09, 1.09)), V(.5, .15, .2))); }
    g.add(rol(t, 'miel')); teci.push(t); }
  const nav = new Multe(sfera(1), mat(CUL.canal, { em: .3 }), n * 26); let k = 0; for (let i = 0; i < n; i++) for (let j = 0; j < 26; j++) { const a = j * 2.4; nav.pune(k++, V(x0 + i * per + (j % 5 - 2) * .05, Math.cos(a) * .44, Math.sin(a) * .44), .05); } g.add(rol(nav, 'nod'));
  const io = new Particule(n * 14, CUL.sodiu, .6); g.add(rol(io, 'nod'));
  /* axonul fără mielină, pentru comparație */
  const ax2 = new THREE.CylinderGeometry(.24, .24, lung, 14, 160, true).rotateZ(Math.PI / 2), c2 = new Float32Array(ax2.attributes.position.count * 3); ax2.setAttribute('color', new THREE.BufferAttribute(c2, 3)); const j2 = mesa(ax2, mat('#ffffff', { rim: .4, varf: true, fr: 3 }), V(0, -4.4, 0)); g.add(rol(j2, 'gol'));
  et.push({ p: () => V(x0 + 3 * per, .55, .4).add(g.position), text: 'Nod Ranvier, canale de Na⁺', cls: 'cy', imp: 3, rol: 'nod' }, { p: () => V(x0 + 1.5 * per, 1.05, 0).add(g.position), text: prez ? 'Celula Schwann și mielina ei' : 'Mielină de la oligodendrocit', cls: 'av', imp: 2, rol: 'miel' }, { p: () => V(-4, -4.1, 0).add(g.position), text: 'Axon fără mielină, mai lent', cls: 'sec', imp: 2, rol: 'gol' }, { p: S => dem && S.boala > .1 ? V(x0 + 3.5 * per, -.6, .5).add(g.position) : null, text: 'Segment demielinizat', cls: 'av', imp: 5, rol: 'ax' });
  const rep = new THREE.Color('#4f7fb8'), var_ = new THREE.Color('#ffb733'), hip = new THREE.Color('#2e4fa8'), cc = new THREE.Color(); const cul = v => v > 0 ? cc.copy(rep).lerp(var_, taie(v)) : cc.copy(rep).lerp(hip, taie(-v * 9));
  const les = i => dem && i >= 2 && i <= 4;
  return { grup: g, tinta: V(x0 + 3 * per, .5, .1).add(g.position), raport: .06, durata: 8, scara: 200, unit: 'µm', ceata: 3.4, vedere: () => [0, V(0, .3, 0), 1.18], titlu: 'Conducerea saltatorie', erou: 'ax nod', intro: dem ? null : 'Sus, un axon izolat cu mielină. Jos, unul gol. Urmărește care este mai rapid.', focus: f => dem ? 'ax miel nod' : f < .3 ? 'ax nod' : f < .6 ? 'ax miel' : 'ax nod gol', nota: 'Nodul are în realitate în jur de 1 µm, iar internodul zeci sau sute de µm: aici nodul este mărit ca să se vadă. Forma impulsului vine din ecuațiile Hodgkin-Huxley; întârzierea pe segmentul bolnav este aleasă ilustrativ.', surse: [SRC.arancibia, SRC.hh],
    faze: dem ? [[0, 'Impulsul sare rapid între noduri'], [.25, 'Ajunge la segmentul fără mielină, unde curentul se pierde prin membrană'], [.5, 'Conducerea încetinește; dacă leziunea e mare, se oprește'], [.8, 'Blocul de conducere explică semnele clinice']] : [[0, 'Sodiul intră la nod și depolarizează membrana'], [.3, 'Curentul trece rapid pe sub mielină până la nodul următor'], [.6, 'Impulsul se reface la fiecare nod: conducere saltatorie']],
    etichete: () => et, pas(f, t, S) {
      const b = dem ? S.boala : 0, med = p.med ? S.med : 0, D = []; let a = 0; const stop = b > .75 ? 3 : med > .5 ? 3 : 99; for (let i = -1; i <= n; i++) { D.push(i > stop ? 99 : a); a += les(i) ? .42 + b * 2.6 : .42; } const tm = f * 9 - .4, v = PA().v;
      const vx = x => { const u = (x - x0) / per + 1, i = Math.floor(u), r = u - i; if (i < 0 || i >= D.length - 1) return 0; const e = Math.min(r, 1 - r), sl = 1 - Math.min(1, e * 2) * .72 * (1 - b * (les(i - 1) ? 1 : 0) * .3); return v((tm - lin(D[i], D[i + 1] > 90 ? D[i] + 2 : D[i + 1], r)) * 1.5) * sl * (D[i] > 90 ? 0 : D[i + 1] > 90 ? 1 - r : 1); };
      for (let i = 0; i < q.count; i++) cul(vx(ds[i])).toArray(col, i * 3); ax.attributes.color.needsUpdate = true; const p2 = ax2.attributes.position; for (let i = 0; i < p2.count; i++) cul(v((tm - (p2.getX(i) + lung / 2) * .36) * 1.5)).toArray(c2, i * 3); ax2.attributes.color.needsUpdate = true;
      teci.forEach((x, i) => { const o = les(i - 1) ? 1 - b : 1; x.visible = o > .05; x.scale.set(1, lin(.5, 1, o), lin(.5, 1, o)); });
      for (let i = 0; i < n; i++) { const z = v((tm - D[i + 1]) * 1.5); for (let j = 0; j < 14; j++) { const u = (t * .9 + j / 14) % 1, an = j * 2.4 + i; if (z > .15 && D[i + 1] < 90 && !(med > .5 && i > 2)) { const r = lin(1.5, .2, u); io.pune(i * 14 + j, x0 + i * per + (j % 3 - 1) * .07, Math.cos(an) * r, Math.sin(an) * r); } else io.pune(i * 14 + j, x0 + i * per + (j % 5 - 2) * .12, Math.cos(an) * (1.25 + (j % 4) * .12), Math.sin(an) * (1.25 + (j % 4) * .12)); } }
    } };
}
