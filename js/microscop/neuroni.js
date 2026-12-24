/* Neuroni: morfologii reale (Allen Cell Types și colecția din date/morfologii) sau, unde lipsesc, arbori generați după dimensiuni publicate.
   Potențialul de acțiune este soluția ecuațiilor Hodgkin-Huxley (sim/hh.js), întârziată cu distanța față de corpul celular. */
import { simulatePatch } from '../../sim/hh.js';
import { THREE, V, CUL, MOBIL, mat, mesa, Multe, Particule, sfera, celula, organic, tub, curba, uneste, muta, pas, clopot, lin, taie, sansa, intre, SUS, zg } from './baza.js';
import { VERS } from './molecule.js';

/* potențialul de acțiune ca textură 1D: 0 = repaus, 1 = vârf */
let vt = null; export const TPA = 12;
export const PA = () => vt ??= (() => { const s = simulatePatch({ T: 18.5, tMax: TPA, stim: t => t < .3 ? 45 : 0 }), n = 256, d = new Float32Array(n), mx = Math.max(...s.v); for (let i = 0; i < n; i++) d[i] = s.v[Math.floor(i / n * (s.v.length - 1))] / mx; const t = new THREE.DataTexture(d, n, 1, THREE.RedFormat, THREE.FloatType); t.minFilter = t.magFilter = THREE.NearestFilter; t.needsUpdate = true; return { tex: t, s, v: ms => ms < 0 || ms >= TPA ? 0 : d[Math.floor(ms / TPA * n)] }; })();

/* material care luminează unde ajunge impulsul. ds: µm de la corp (pozitiv pe axon, negativ pe dendrite) */
export function matImpuls(c, U, o = {}) {
  const m = mat(c, o), v = m.onBeforeCompile;
  m.onBeforeCompile = p => {
    v(p); Object.assign(p.uniforms, U, { pa: { value: PA().tex } });
    p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute float ds; varying float vD;').replace('#include <begin_vertex>', '#include <begin_vertex>\n vD=ds;');
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nvarying float vD; uniform sampler2D pa; uniform float tm,va,vd,ep,lung,bol;')
      .replace('#include <opaque_fragment>', `#include <opaque_fragment>
 float ms=tm-(vD>0.?vD/va:-vD/vd); float vm=ms<0.||ms>=${TPA.toFixed(1)}?0.:texture2D(pa,vec2(ms/${TPA.toFixed(1)},.5)).r;
 float ap=clamp(vm,0.,1.)*(vD>0.?1.:exp(vD/lung*1.6)); gl_FragColor.rgb=mix(gl_FragColor.rgb,vec3(1.,.72,.2)*1.25,ap*.92);
 float hy=clamp(-vm*8.,0.,1.)*.35; gl_FragColor.rgb=mix(gl_FragColor.rgb,vec3(.25,.45,1.),hy);
 if(vD<0.&&ep>0.){ float q=(-vD-lung*(1.-ep))/(lung*.16); gl_FragColor.rgb+=vec3(.1,.75,.9)*exp(-q*q)*.8*(1.-ep*.4); }`);
  };
  m.customProgramCacheKey = () => 'imp' + (m.opacity < 1); return m;
}
export const uImpuls = () => ({ tm: { value: -1 }, va: { value: 400 }, vd: { value: 260 }, ep: { value: 0 }, lung: { value: 400 }, bol: { value: 0 } });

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
  piramidal: { cheie: 'piramidal-l3', nume: 'Neuron piramidal', pir: 1, spini: 1, t: [{ tip: 4, d: [0, 1, 0], L: 160, r: 2.6, niv: 3, sc: .6, unghi: .7 }, ...[0, 1, 2, 3, 4].map(i => ({ d: [Math.cos(i * 1.26), -.35, Math.sin(i * 1.26)], L: 55, r: 1.4, niv: 2, sc: .9 })), AX(300)] },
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
export async function neuron(tip) {
  if (mem.has(tip)) return mem.get(tip); const T = TIPURI[tip] || TIPURI.piramidal;
  const f = (async () => { let N = null, real = T.real, sursa = null; const cale = T.swc || await lista().then(l => { const x = l.fisiere?.find(x => x.cheie === T.cheie); if (x) { real = x.descriere; sursa = x; } return x && 'date/morfologii/' + x.fisier; }); if (cale) try { const r = await fetch(cale + VERS); if (r.ok) N = aseaza(dinSWC(await r.text()), true); } catch {} if (!N) { N = genereaza(T.t ? T : TIPURI.piramidal, 11); real = null; }
    let y0 = 0, y1 = 0, rx = 0, dmax = 0; const soma = [...N.entries()].find(([, a]) => a.t === 1); soma[1].ds = 0; const st = [soma[0]]; while (st.length) { const k = st.pop(), a = N.get(k); for (const c of a.c) { const b = N.get(c); b.ds = a.ds + a.p.distanceTo(b.p); st.push(c); if (b.t !== 2) dmax = Math.max(dmax, b.ds); } }
    for (const a of N.values()) { if (a.ds === undefined) { a.sters = true; continue; } y0 = Math.min(y0, a.p.y); y1 = Math.max(y1, a.p.y); rx = Math.max(rx, Math.abs(a.p.x)); }
    return { N, T, tip, real, sursa, soma: soma[1], rs: T.real ? Math.max(7, Math.min(16, soma[1].r)) : Math.max(4, Math.min(32, soma[1].r)), id0: soma[0], y0, y1, rx, dmax: dmax || 100 }; })();
  mem.set(tip, f); return f;
}
/* geometria arborelui, pe ramuri; pas = câte puncte se sar */
export function geoNeuron(n, { lat = 6, sari = 1, axon = true, rmin = .35, gros = 1 } = {}) {
  const L = [], st = n.soma.c.map(c => [n.id0, c]);
  while (st.length) {
    const [a, b] = st.pop(), P = [], R = [], D = []; let k = b; const A = n.N.get(a), ax = n.N.get(b).t === 2; if (ax && !axon) continue; const pune = x => { P.push(x.p); R.push(Math.max(rmin, x.r * gros)); D.push((ax ? 1 : -1) * Math.max(.01, x.ds)); };
    if (a === n.id0) { P.push(n.N.get(b).p.clone().setLength(Math.min(n.rs * .5, n.N.get(b).p.length() * .5))); R.push(Math.max(n.N.get(b).r * 1.7, 1)); D.push((ax ? 1 : -1) * .01); } else pune(A); let i = 0;
    for (;;) { const x = n.N.get(k); if (i++ % sari === 0 || x.c.length !== 1) pune(x); if (x.c.length !== 1) { x.c.forEach(c => st.push([k, c])); break; } k = x.c[0]; }
    if (P.length > 1) L.push(tub(P, R, lat, { ds: D }, sari < 3));
  }
  return uneste(L);
}

const SRC = { ss: ['Schikorski și Stevens, J Neurosci 1997;17:5858', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6573206'], hh: ['Hodgkin și Huxley, J Physiol 1952;117:500 (ecuațiile)', 'https://doi.org/10.1113/jphysiol.1952.sp004764'], allen: ['Allen Cell Types Database', 'https://celltypes.brain-map.org/'], arancibia: ['Arancibia-Cárcamo et al., eLife 2017;6:e23329', 'https://elifesciences.org/articles/23329'], braak: ['Braak et al., Acta Neuropathol 2006;112:389', 'https://doi.org/10.1007/s00401-006-0127-z'], braakpd: ['Braak et al., Cell Tissue Res 2004;318:121', 'https://pubmed.ncbi.nlm.nih.gov/15338272/'] };
export { SRC };

/* încadrarea celulei în scena ei; țesuturile o folosesc ca trecerea să fie continuă */
export const cadru = n => { const h = Math.max(n.y1 - n.y0, n.rx * 2), H = Math.min(h, 760); return { sc: 17 / H, cy: (n.y1 + n.y0) / 2 * (h > 760 ? .5 : 1) }; };
/* ---------- celula ---------- */
/* p: {neuron, boala:'tau'|'lewy'|'ischemie'|'descarcari'|null, text} */
export async function scenaNeuron(p) {
  const n = await neuron(p.neuron || 'piramidal'), g = new THREE.Group(), U = uImpuls(), rnd = sansa(21);
  const { sc, cy } = cadru(n), corp = new THREE.Group(); corp.scale.setScalar(sc); corp.position.y = -cy * sc; g.add(corp);
  U.lung.value = n.dmax; U.vd.value = n.dmax / 1.2; U.va.value = Math.max(120, (-n.y0 + 200) / 1.4);
  const boala = p.boala, cu = boala === 'lewy' || n.tip === 'dopaminergic' ? '#c9b3a0' : CUL.neuron;
  corp.add(mesa(geoNeuron(n, { lat: MOBIL ? 5 : 7, rmin: .8 / Math.max(.6, sc * 24), gros: 1.8 }), matImpuls(cu, U, { rim: .5 })));
  /* corpul, transparent, cu nucleu, corpi Nissl și mitocondrii */
  const R = n.rs * 1.12, gs = celula(R, .1, 1.1, 3, 4); if (n.T.pir) { const q = gs.attributes.position; for (let i = 0; i < q.count; i++) { const y = q.getY(i) / R, k = 1 - .3 * y; q.setXYZ(i, q.getX(i) * k, q.getY(i) * (y > 0 ? 1.45 : 1), q.getZ(i) * k); } gs.computeVertexNormals(); }
  gs.setAttribute('ds', new THREE.BufferAttribute(new Float32Array(gs.attributes.position.count).fill(.01), 1)); const ms = matImpuls(cu, U, { op: .34, rim: .75 }); corp.add(mesa(gs, ms));
  corp.add(mesa(celula(R * .46, .04, 1, 5), mat(CUL.nucleu, { op: .8, rim: .5 })), mesa(sfera(2), mat('#ffd0f0', { em: .3 }), V(R * .1, R * .05, R * .1), R * .13));
  const nis = new Multe(celula(1, .3, 2, 9, 1), mat('#8b74e8', { rim: .2 }), 40); for (let i = 0; i < 40; i++) nis.pune(i, V(rnd() - .5, rnd() - .5, rnd() - .5).normalize().multiplyScalar(R * (.55 + rnd() * .28)), R * (.045 + rnd() * .05)); corp.add(nis);
  if (n.tip === 'dopaminergic') { const m = new Multe(sfera(1), mat('#4a2f22', { rim: .1 }), 70); for (let i = 0; i < 70; i++) m.pune(i, V(rnd() - .5, -.3 - rnd() * .4, rnd() - .5).normalize().multiplyScalar(R * (.5 + rnd() * .35)), R * (.04 + rnd() * .05)); corp.add(m); }
  /* spini dendritici */
  const dn = [...n.N.values()].filter(a => a.t !== 1 && a.t !== 2 && !a.sters && a.ds > R * 2.2), et = []; let sp = null;
  const alege = dn.filter(a => a.p.z > -20 && Math.abs(a.ds - n.dmax * .42) < n.dmax * .16).sort((a, b) => b.p.x + b.p.z * .5 - a.p.x - a.p.z * .5)[0] || dn[0] || n.soma; const rs = Math.max(1.1, 13 / (sc * 340));
  if (n.T.spini) { const k = MOBIL ? 1300 : 2600; sp = new Multe(uneste([tub([V(0, 0, 0), V(0, 1.1, 0)], .16, 5), muta(sfera(1), 0, 0, 0).scale(.38, .3, .38).translate(0, 1.25, 0)]), mat(cu, { rim: .5 }), k); for (let i = 0; i < k; i++) { const a = dn[Math.floor(rnd() * dn.length)], d = V(rnd() - .5, rnd() - .5, rnd() - .5).normalize(); sp.pune(i, a.p.clone().add(V((rnd() - .5) * 6, (rnd() - .5) * 6, (rnd() - .5) * 3)).lerp(a.p, .75), 1.15 * rs * (.7 + rnd() * .7), intre(SUS, d)); } corp.add(sp); }
  /* axonul aferent și butonul care duce la sinapsă */
  const s0 = alege.p.clone(), sus = s0.clone().add(V(0, alege.r + 1.4 * rs, 0)), U2 = uImpuls(); U2.va.value = 160; const af = curba([s0.clone().add(V(170, 120, 40)), s0.clone().add(V(90, 60, -10)), s0.clone().add(V(24, 26, 8)), sus.clone().add(V(0, 3.4 * rs, 0))], 60), da = af.map((_, i) => .01 + i / 60 * 200);
  const psu = n.tip === 'pseudounipolar'; if (!psu) corp.add(mesa(tub(af, af.map((_, i) => (i > 56 ? 1.2 : .75) * rs), 7, { ds: da }), matImpuls(CUL.axon, U2, { rim: .6 }))); corp.add(mesa(muta(celula(1, .08), 0, 0, 0), mat(CUL.presin, { rim: .8, em: .25 }), sus.clone().add(V(0, 2.4 * rs, 0)), V(2.1, 1.7, 2.1).multiplyScalar(rs)), mesa(sfera(2), mat(CUL.postsin, { rim: .6, em: .2 }), sus.clone().add(V(0, .1, 0)), rs * 1.05));
  if (!psu) { const alt = new Multe(sfera(1), mat(CUL.presin, { rim: .5 }), 60); for (let i = 0; i < 60; i++) { const a = dn[Math.floor(rnd() * dn.length)] || alege; alt.pune(i, a.p.clone().add(V(rnd() - .5, rnd() - .5, rnd() - .5).normalize().multiplyScalar(2.2 * rs)), rs * 1.1); } corp.add(alt); }
  /* mielina pe porțiunea de axon continuată schematic */
  const cap = [...n.N.values()].filter(a => a.t === 2 && !a.sters).sort((a, b) => b.ds - a.ds)[0]; let miel = null;
  if (cap && n.tip !== 'granular' && n.tip !== 'dopaminergic') { const d = cap.p.clone().normalize(), P = curba([cap.p, cap.p.clone().addScaledVector(d, 90).add(V(10, 0, 6)), cap.p.clone().addScaledVector(d, 230).add(V(-6, 0, 0))], 40); corp.add(mesa(tub(P, 1, 6, { ds: P.map((_, i) => cap.ds + i * 5.8) }), matImpuls(CUL.axon, U))); miel = new THREE.Group(); for (let k = 0; k < 4; k++) miel.add(mesa(tub(P.slice(2 + k * 10, 10 + k * 10), P.slice(2 + k * 10, 10 + k * 10).map((_, i, a) => 2.6 * Math.sin(Math.PI * (i + .8) / (a.length + .6)) ** .35), 9), mat(CUL.mielina, { op: .55, rim: .4 }))); corp.add(miel); et.push({ p: () => P[16].clone().multiplyScalar(sc).add(corp.position), text: 'Teacă de mielină', cls: 'sec', imp: 1 }); }
  /* leziuni */
  let lez = null;
  if (boala === 'tau') { const G = []; for (let i = 0; i < 26; i++) { const a = rnd() * 6.28, r = R * (.48 + rnd() * .3); G.push(tub(curba([V(Math.cos(a) * r, -R * .7, Math.sin(a) * r), V(Math.cos(a + .5) * r * 1.05, 0, Math.sin(a + .5) * r), V(Math.cos(a + 1) * r * .35, R * (1.1 + rnd() * .8), Math.sin(a + 1) * r * .35)], 14), R * .035, 5)); } lez = new THREE.Group(); lez.add(mesa(uneste(G), mat(CUL.tau, { em: .35, rim: .5 })));
    const pl = new THREE.Group(); pl.position.copy(V(-95, 30, 0)); const F = []; for (let i = 0; i < 150; i++) { const d = V(rnd() - .5, rnd() - .5, rnd() - .5).normalize(); F.push(tub([d.clone().multiplyScalar(4 + rnd() * 6), d.clone().multiplyScalar(16 + rnd() * 14).add(V(rnd() * 4, rnd() * 4, rnd() * 4))], .5, 4)); } pl.add(mesa(uneste(F), mat(CUL.placa, { rim: .4 })), mesa(celula(9, .25, 2, 2), mat('#ffcf6b', { em: .25 }))); for (let i = 0; i < 5; i++) { const m = microglie(20 + i); m.scale.setScalar(.62); m.position.copy(V(Math.cos(i * 1.26), Math.sin(i * 1.26), .3).multiplyScalar(44)); pl.add(m); } corp.add(pl); lez.userData.pl = pl; corp.add(lez);
    et.push({ p: S => S.boala > .1 ? pl.position.clone().add(V(0, 34, 0)).multiplyScalar(sc).add(corp.position) : null, text: 'Placă de amiloid β, cu microglii', cls: 'av', imp: 3 }, { p: S => S.boala > .25 ? V(R * 1.2, R * .5, 0).multiplyScalar(sc).add(corp.position) : null, text: 'Ghem neurofibrilar de tau', cls: 'av', imp: 3 }); }
  if (boala === 'lewy') { lez = new THREE.Group(); lez.add(mesa(sfera(3), mat(CUL.lew, { em: .3, rim: .4 }), V(R * .42, -R * .35, R * .35), R * .27), mesa(sfera(3), mat('#f3b4cf', { op: .25, rim: .8 }), V(R * .42, -R * .35, R * .35), R * .38)); corp.add(lez); et.push({ p: S => S.boala > .1 ? V(R * .7, -R * .7, R * .4).multiplyScalar(sc).add(corp.position) : null, text: 'Corp Lewy, cu α-sinucleină', cls: 'av', imp: 3 }); }
  et.push({ p: () => V(-R * 1.1, 0, 0).multiplyScalar(sc).add(corp.position), text: 'Corp celular, cu nucleu', cls: 'acc', imp: 2 }, { p: () => sus.clone().multiplyScalar(sc).add(corp.position), text: psu ? 'Membrana în care coborâm' : 'Sinapsa în care coborâm', cls: 'cy', imp: 3 });
  const vf = dn.length ? dn.reduce((a, b) => (b.p.y > a.p.y ? b : a)).p : V(0, R * 2, 0); et.push({ p: () => vf.clone().multiplyScalar(sc).add(corp.position), text: psu ? 'Un singur axon, care se desparte în T' : n.T.spini ? 'Dendrite cu spini' : 'Dendrite', cls: 'sec', imp: psu ? 2 : 1 }, { p: () => V(0, -R * 2.6, 0).multiplyScalar(sc).add(corp.position), text: psu ? 'Ramurile spre periferie și spre măduvă' : 'Segmentul inițial al axonului', cls: 'sec', imp: 1 });
  return { grup: g, tinta: sus.clone().multiplyScalar(sc).add(corp.position), raport: .035, durata: 9, scara: 10 / sc, unit: 'µm', titlu: n.T.nume, trasa: true, U,
    nota: (n.real ? n.real + '. ' : 'Morfologia este generată după dimensiuni publicate, nu este o celulă reconstruită. ') + 'Prelungirile sunt desenate de aproape două ori mai groase, ca să se vadă. Spinii, butonii și continuarea axonului sunt schematici. Impulsul este soluția Hodgkin-Huxley pentru axonul gigant de calmar, încetinită pentru ochi.',
    surse: [SRC.hh, ...(n.T.real ? [SRC.allen] : n.sursa ? [[`${n.sursa.articol.slice(0, 160)}${n.sursa.articol.length > 160 ? '…' : ''} ${n.sursa.sursa}. ${n.sursa.licenta.split(/[.:(]/)[0].length > 12 ? n.sursa.licenta.split(/[:(]/)[0] : n.sursa.licenta.slice(0, 60)}`, n.sursa.url]] : [])],
    faze: boala === 'descarcari' ? [[0, 'Neuronul primește excitație peste măsură'], [.2, 'Descarcă în salve, sincron cu vecinii'], [.8, 'Potasiul crește în afara celulei și ține excitația']] : psu ? [[0, 'Receptorii din periferie pornesc impulsul'], [.32, 'Impulsul vine pe ramura periferică până la bifurcația în T'], [.55, 'Trece mai departe pe ramura centrală, spre măduvă; corpul celular nu primește sinapse']] : [[0, 'Sinapsele depolarizează dendritele'], [.2, 'Potențialele postsinaptice se adună la corpul celular'], [.32, 'La segmentul inițial se atinge pragul: pornește potențialul de acțiune'], [.42, 'Impulsul coboară pe axon și urcă, mai slab, în dendrite'], [.75, 'Urmează hiperpolarizarea și revenirea la repaus']],
    etichete: () => et, ms: f => (f - .34) * TPA * 1.55,
    pas(f, t, S) {
      const b = S.boala; U2.tm.value = f * 12 - .4; U.ep.value = f < .34 ? taie(f / .32) : 0;
      if (boala === 'descarcari') { const q = (f * 9 / 1.1) % 1; U.tm.value = lin(0, 7, S.med * (p.med ? 1 : 0) > .5 ? (f > .3 ? f * 1.4 : -1) : q); U.ep.value = 0; } else U.tm.value = boala === 'lewy' && b > .92 ? -1 : (f - .34) * TPA * 1.55;
      if (sp) sp.count = Math.round((MOBIL ? 1300 : 2600) * (boala === 'tau' ? 1 - .75 * b : 1));
      if (lez) { lez.children[0].scale.setScalar(boala === 'lewy' ? R * .27 * pas(0, .7, b) + .001 : 1); if (lez.children[1]) lez.children[1].scale.setScalar(R * .38 * pas(0, .7, b) + .001); if (boala === 'tau') { lez.children[0].visible = b > .15; lez.children[0].material.emissiveIntensity = .2 + .4 * b; lez.children[0].scale.set(.7 + .3 * b, .5 + .5 * b, .7 + .3 * b); lez.userData.pl.visible = b > .04; lez.userData.pl.scale.setScalar(pas(0, .8, b) + .01); } }
      ms.opacity = .34 + .2 * (boala ? b : 0);
    } };
}
/* ---------- glie ---------- */
function stea(s, n, L, r, niv, cul, corpR) { const N = genereaza({ soma: corpR, t: jur(n, d => ({ d, L, r, niv, sc: .72, unghi: 1, pasul: 3, zig: .45 }), s) }, s), so = N.get(1); so.ds = 0; const g = new THREE.Group(), m = mat(cul, { rim: .6 }); for (const a of N.values()) a.ds ??= 1; g.add(mesa(geoNeuron({ N, soma: so, id0: 1, rs: corpR }, { lat: 5, rmin: .12, axon: true }), m), mesa(celula(corpR, .15, 1.4, s, 2), m)); return g; }
export const microglie = (s = 1) => stea(s, 6, 13, .8, 2, CUL.micro, 3.4);
export const astrocit = (s = 1) => stea(s, 13, 15, 1, 3, CUL.astro, 4.6);
export async function scenaGlie(p) {
  const g = new THREE.Group(), rnd = sansa(5), U = uImpuls(); U.va.value = 9; const et = [];
  const vas = tub(curba([V(-11, -6, -3), V(-7, 0, -1), V(-7.5, 5, -2), V(-9, 11, -4)], 40), 1.15, 18); g.add(mesa(vas, mat(CUL.vas, { op: .4, rim: .7 }))); const he = new Multe(sfera(2).scale(1, .35, 1), mat(CUL.sange, {}), 14); g.add(he); const cv = new THREE.CatmullRomCurve3([V(-11, -6, -3), V(-7, 0, -1), V(-7.5, 5, -2), V(-9, 11, -4)]);
  const as = astrocit(3); as.scale.setScalar(.2); as.position.set(-3.4, 2.2, 0); g.add(as); const pic = []; for (const [a, b] of [[V(-4, 2.4, 0), V(-6.3, 2.6, -.8)], [V(-3.9, 1.6, 0), V(-6.2, -.6, -.6)], [V(-3.7, 3, 0), V(-6.5, 5.4, -1.2)]]) { pic.push(tub(curba([a, a.clone().lerp(b, .5).add(V(0, .3, .2)), b], 12), [...Array(13)].map((_, i) => i > 8 ? .16 + (i - 8) * .13 : .16), 8)); pic.push(muta(celula(1, .1, 1, 2, 2).scale(.35, .95, .8), b.x - .05, b.y, b.z)); } g.add(mesa(uneste(pic), mat(CUL.astro, { op: .85, rim: .6 })));
  /* oligodendrocitul și axonii lui */
  const ol = mesa(celula(1, .1, 1.2, 4), mat(CUL.oligo, { rim: .5 }), V(4.2, 1.2, 0), .85); g.add(ol, mesa(sfera(2), mat('#7a5a2a'), V(4.2, 1.2, .4), .42)); const M = [], N2 = []; const teci = [];
  [[-1.5, 5.6], [1.6, -3.2], [-.6, -6], [.8, 8]].forEach(([z, y], k) => { const P = curba([V(-1, y - .6, z), V(3, y, z), V(7, y + .3, z), V(12, y - .2, z)], 80); N2.push(tub(P, .2, 8, { ds: P.map((_, i) => .01 + i * .165) })); for (const [a, b] of [[4, 28], [31, 55], [58, 79]]) { const q = P.slice(a, b), t = mesa(tub(q, q.map((_, i) => .46 * Math.sin(Math.PI * (i + .7) / (q.length + .4)) ** .25), 12), mat(CUL.mielina, { op: .6, rim: .5 })); teci.push(t); g.add(t); if (a === 31) M.push(tub(curba([V(4.2, 1.2, 0), V(4.4, lin(1.2, y, .5), z * .6 + .3), P[43]], 14), .1, 6)); } });
  g.add(mesa(uneste(N2), matImpuls(CUL.axon, U)), mesa(uneste(M), mat(CUL.oligo, { rim: .5 })));
  const mi = microglie(9); mi.scale.setScalar(.17); g.add(mi); const ep = p.ependim ? 1 : 0;
  et.push({ p: () => as.position, text: 'Astrocit', cls: 'vd', imp: 3 }, { p: () => V(-6.4, -.6, -.4), text: 'Picior perivascular', cls: 'vd', imp: 2 }, { p: () => V(-8.7, 8, -3), text: 'Capilar', cls: 'sec', imp: 1 }, { p: () => V(4.2, 1.2, .8), text: 'Oligodendrocit', cls: 'av', imp: 3 }, { p: () => V(6.6, 5.9, -1.5), text: 'Mielină', cls: 'sec', imp: 2 }, { p: () => mi.position, text: 'Microglie', cls: 'ro', imp: 3 });
  const dem = p.boala === 'demiel', lim = []; if (dem) for (let i = 0; i < 8; i++) { const l = mesa(celula(.42, .15, 2, i, 2), mat('#7fa8ff', { rim: .5 })); lim.push(l); g.add(l); }
  return { grup: g, tinta: V(6.4, 5.9, -1.5), raport: .06, durata: 10, scara: 40, unit: 'µm', titlu: 'Celulele gliale', nota: 'Celulele sunt generate schematic, după formele descrise în impregnația argentică și în imunofluorescență. Mărimile și numărul de axoni pe oligodendrocit sunt simplificate.', surse: [SRC.arancibia],
    faze: dem ? [[0, 'Limfocitele trec din capilar în țesut'], [.25, 'Microgliile și macrofagele atacă mielina'], [.55, 'Teaca se subțiază, iar impulsul încetinește'], [.8, 'Rămân axoni descoperiți și astrocite cicatriciale']] : [[0, 'Astrocitul înconjoară capilarul cu picioarele perivasculare'], [.3, 'Oligodendrocitul învelește mai mulți axoni'], [.6, 'Microglia își mișcă prelungirile și supraveghează țesutul']], etichete: () => et,
    pas(f, t, S) { const b = dem ? S.boala : 0; mi.position.set(1.4 + Math.sin(t * .3) * .8 + b * 2.5, -.6 + b * 4 * pas(.2, .5, f), 1.6); mi.rotation.z = Math.sin(t * .5) * .3; U.tm.value = (f * 3 % 1) * 5 - .5; U.va.value = 9 * (1 - .7 * b); for (let i = 0; i < 14; i++) { const u = (t * .06 + i / 14) % 1, q = cv.getPoint(u); he.pune(i, q, .62, intre(SUS, cv.getTangent(u))); } teci.forEach((x, i) => { const k = 1 - b * pas(.2 + (i % 5) * .08, .6 + (i % 5) * .08, f); x.material.opacity = .6 * k; x.visible = k > .04; }); lim.forEach((l, i) => { const u = pas(i * .04, .3 + i * .05, f); l.position.copy(V(-7.4, i * 1.1 - 3, -1)).lerp(V(2 + (i % 4) * 2.2, 5.6 - (i % 3) * 3.4, .6), u); l.visible = b > .05; }); } };
}

/* ---------- axonul mielinizat, conducerea saltatorie ---------- */
export async function scenaAxon(p) {
  const g = new THREE.Group(), n = 7, per = 3.6, x0 = -(n - 1) / 2 * per, et = [], dem = p.boala === 'demiel', prez = p.sistem === 'snp';
  const lung = 26, ax = new THREE.CylinderGeometry(.42, .42, lung, 20, 160, true).rotateZ(Math.PI / 2), q = ax.attributes.position, ds = new Float32Array(q.count); const V0 = new Float32Array(n + 2);
  const col = new Float32Array(q.count * 3).fill(1); ax.setAttribute('color', new THREE.BufferAttribute(col, 3)); for (let i = 0; i < q.count; i++) ds[i] = q.getX(i); g.position.y = 1.6; const ma = mat('#ffffff', { rim: .4, varf: true, em: 0 }); g.add(mesa(ax, ma));
  const teci = [], caz = []; for (let i = -1; i < n; i++) { const a = x0 + i * per + .16, b = a + per - .32, P = curba([V(a, 0, 0), V((a + b) / 2, 0, 0), V(b, 0, 0)], 26), t = new THREE.Group(); [1.02, .86, .7].forEach((r, k) => t.add(mesa(tub(P, P.map((_, j) => .45 + (r - .45) * Math.min(1, Math.sin(Math.PI * (j + .3) / 26.6) * 3.2)), 26, {}, false), mat(CUL.mielina, { op: k ? .24 : .4, rim: .55, fata: true })))); if (prez) t.add(mesa(sfera(2), mat('#7a68c8', { rim: .4 }), V((a + b) / 2, 1.05, .2), V(.5, .2, .3))); g.add(t); teci.push(t); }
  const nav = new Multe(sfera(1), mat(CUL.canal, { em: .3 }), n * 26); let k = 0; for (let i = 0; i < n; i++) for (let j = 0; j < 26; j++) { const a = j * 2.4; nav.pune(k++, V(x0 + i * per + (j % 5 - 2) * .05, Math.cos(a) * .44, Math.sin(a) * .44), .05); } g.add(nav);
  const io = new Particule(n * 14, CUL.sodiu, .42); g.add(io);
  /* axonul fără mielină, pentru comparație */
  const ax2 = new THREE.CylinderGeometry(.24, .24, lung, 14, 160, true).rotateZ(Math.PI / 2), c2 = new Float32Array(ax2.attributes.position.count * 3); ax2.setAttribute('color', new THREE.BufferAttribute(c2, 3)); const j2 = mesa(ax2, mat('#ffffff', { rim: .4, varf: true }), V(0, -4.4, 0)); g.add(j2);
  et.push({ p: () => V(x0 + 3 * per, .55, .4).add(g.position), text: 'Nod Ranvier, plin cu canale de sodiu', cls: 'cy', imp: 3 }, { p: () => V(x0 + 1.5 * per, 1.05, 0).add(g.position), text: prez ? 'Celula Schwann și mielina ei' : 'Mielină de la oligodendrocit', cls: 'sec', imp: 2 }, { p: () => V(-4, -4.1, 0).add(g.position), text: 'Axon fără mielină: impuls continuu, mai lent', cls: 'sec', imp: 2 }, { p: S => dem && S.boala > .1 ? V(x0 + 3.5 * per, -.6, .5).add(g.position) : null, text: 'Segment demielinizat', cls: 'av', imp: 3 });
  const rep = new THREE.Color('#4f7fb8'), var_ = new THREE.Color('#ffb733'), hip = new THREE.Color('#2e4fa8'), cc = new THREE.Color(); const cul = v => v > 0 ? cc.copy(rep).lerp(var_, taie(v)) : cc.copy(rep).lerp(hip, taie(-v * 9));
  const les = i => dem && i >= 2 && i <= 4;
  return { grup: g, tinta: V(x0 + 3 * per, .5, .1).add(g.position), raport: .06, durata: 8, scara: 200, unit: 'µm', titlu: 'Conducerea saltatorie', nota: 'Nodul are în realitate în jur de 1 µm, iar internodul zeci sau sute de µm: aici nodul este mărit ca să se vadă. Forma impulsului vine din ecuațiile Hodgkin-Huxley; întârzierea pe segmentul bolnav este aleasă ilustrativ.', surse: [SRC.arancibia, SRC.hh],
    faze: dem ? [[0, 'Impulsul sare rapid între noduri'], [.25, 'Ajunge la segmentul fără mielină, unde curentul se pierde prin membrană'], [.5, 'Conducerea încetinește; dacă leziunea e mare, se oprește'], [.8, 'Blocul de conducere explică semnele clinice']] : [[0, 'Sodiul intră la nod și depolarizează membrana'], [.3, 'Curentul trece rapid pe sub mielină până la nodul următor'], [.6, 'Impulsul se reface la fiecare nod: conducere saltatorie']],
    etichete: () => et, pas(f, t, S) {
      const b = dem ? S.boala : 0, med = p.med ? S.med : 0, D = []; let a = 0; const stop = b > .75 ? 3 : med > .5 ? 3 : 99; for (let i = -1; i <= n; i++) { D.push(i > stop ? 99 : a); a += les(i) ? .42 + b * 2.6 : .42; } const tm = f * 9 - .4, v = PA().v;
      const vx = x => { const u = (x - x0) / per + 1, i = Math.floor(u), r = u - i; if (i < 0 || i >= D.length - 1) return 0; const e = Math.min(r, 1 - r), sl = 1 - Math.min(1, e * 2) * .72 * (1 - b * (les(i - 1) ? 1 : 0) * .3); return v((tm - lin(D[i], D[i + 1] > 90 ? D[i] + 2 : D[i + 1], r)) * 1.5) * sl * (D[i] > 90 ? 0 : D[i + 1] > 90 ? 1 - r : 1); };
      for (let i = 0; i < q.count; i++) cul(vx(ds[i])).toArray(col, i * 3); ax.attributes.color.needsUpdate = true; const p2 = ax2.attributes.position; for (let i = 0; i < p2.count; i++) cul(v((tm - (p2.getX(i) + lung / 2) * .36) * 1.5)).toArray(c2, i * 3); ax2.attributes.color.needsUpdate = true;
      teci.forEach((x, i) => { const o = les(i - 1) ? 1 - b : 1; x.visible = o > .05; x.scale.set(1, lin(.5, 1, o), lin(.5, 1, o)); });
      for (let i = 0; i < n; i++) { const z = v((tm - D[i + 1]) * 1.5); for (let j = 0; j < 14; j++) { const u = (t * .9 + j / 14) % 1, an = j * 2.4 + i; if (z > .15 && D[i + 1] < 90 && !(med > .5 && i > 2)) { const r = lin(1.5, .2, u); io.pune(i * 14 + j, x0 + i * per + (j % 3 - 1) * .07, Math.cos(an) * r, Math.sin(an) * r); } else io.pune(i * 14 + j, x0 + i * per + (j % 5 - 2) * .12, Math.cos(an) * (1.25 + (j % 4) * .12), Math.sin(an) * (1.25 + (j % 4) * .12)); } }
    } };
}
