/* Proteine din Protein Data Bank, desenate ca panglici, în membrana lor.
   Axa y este perpendiculara pe membrană, cu exteriorul celulei în sus. Unitatea fișierelor: 0,1 Å. */
import { rol, art, jos, THREE, V, CUL, MOBIL, mat, mesa, Multe, Particule, sfera, tub, uneste, muta, pas, clopot, lin, taie, sansa, intre, SUS } from './baza.js';

const cache = new Map();
export const VERS = new URL(import.meta.url).search;
export const aduceMol = id => { if (!cache.has(id)) cache.set(id, fetch(`date/molecule/${id}.json${VERS}`).then(r => { if (!r.ok) throw new Error(id); return r.json(); }).catch(e => { cache.delete(id); throw e; })); return cache.get(id); };

const SUBCUL = ['#8f7ce0', '#3fb4c9', '#d98fb4', '#d9a24a', '#6fbf8a', '#c97a6a'];
export const ROLCUL = { receptor: '#9d86ff', receptor2: '#5cb8d6', alfa: '#ffb454', beta: '#46b98f', gama: '#d4e05a', peptid: '#ff5d73', RAMP1: '#7fa3d9' };
const EL = { C: '#c9d2e6', N: '#5b8cff', O: '#ff5a4f', S: '#ffd23f', F: '#7fe07f', CL: '#7fe07f', BR: '#b5653a', P: '#ff9a3d', NA: '#ffd75e', K: '#b48cff', CA: '#ffb454', MG: '#8fe07a' };

/* Panglica unui lanț. Întoarce geometria activă și, dacă există, deplasarea spre forma inactivă. */
function panglica(L, sc, sub) {
  const n = L.nr.length, geo = [], c = k => V(L.ca[k * 3], L.ca[k * 3 + 1], L.ca[k * 3 + 2]).multiplyScalar(.1 * sc), d = L.d;
  let i0 = 0;
  for (let i = 1; i <= n; i++) if (i === n || L.nr[i] - L.nr[i - 1] > 1 || c(i).distanceTo(c(i - 1)) > 4.6 * sc) { if (i - i0 > 2) geo.push(bucata(i0, i)); i0 = i; }
  return geo.length ? uneste(geo) : null;
  function bucata(a, b) {
    const m = b - a, P = [], O = [], S = [];
    for (let k = a; k < b; k++) { P.push(c(k)); O.push(V(L.o[k * 3], L.o[k * 3 + 1], L.o[k * 3 + 2]).normalize()); S.push(L.ss[k]); }
    for (let k = 1; k < m; k++) if (O[k].dot(O[k - 1]) < 0) O[k].negate();
    const Pn = P.map((p, k) => S[k] === 'E' && k && k < m - 1 ? p.clone().multiplyScalar(2).add(P[k - 1]).add(P[k + 1]).multiplyScalar(.25) : p);
    const D = d ? P.map((_, k) => V(d[(a + k) * 3], d[(a + k) * 3 + 1], d[(a + k) * 3 + 2]).multiplyScalar(.1 * sc)) : null;
    const cr = (A, k, t) => { const p0 = A[Math.max(0, k - 1)], p1 = A[k], p2 = A[Math.min(m - 1, k + 1)], p3 = A[Math.min(m - 1, k + 2)], t2 = t * t, t3 = t2 * t; return V().addScaledVector(p0, -.5 * t3 + t2 - .5 * t).addScaledVector(p1, 1.5 * t3 - 2.5 * t2 + 1).addScaledVector(p2, -1.5 * t3 + 2 * t2 + .5 * t).addScaledVector(p3, .5 * t3 - .5 * t2); };
    const pos = [], nor = [], del = [], ix = [], lat = 8; let r = 0;
    for (let k = 0; k < m; k++) for (let q = 0; q < (k === m - 1 ? 1 : sub); q++) {
      const t = q / sub, p = cr(Pn, k, t), T = cr(Pn, k, Math.min(1, t + .1)).sub(cr(Pn, k, Math.max(0, t - .1))).normalize(), o = O[k].clone().lerp(O[Math.min(m - 1, k + 1)], t);
      const s = S[k]; let w = .32, h = .32;
      if (s === 'H') { w = 1.35; h = .3; } else if (s === 'E') { w = S[k + 1] === 'E' || k === m - 1 ? 1.15 : lin(2, .32, t); h = .28; }
      if (s !== 'E' && S[k + 1] && S[k + 1] !== s && S[k + 1] !== '-') { w = lin(w, S[k + 1] === 'H' ? 1.35 : 1.15, t); } else if (s === 'H' && S[k + 1] === '-') w = lin(w, .32, t);
      const B = o.addScaledVector(T, -o.dot(T)).normalize(), N = T.clone().cross(B); const de = D && cr(D, k, t);
            const lw = B, lh = N;
      for (let j = 0; j < lat; j++) { const g = j / lat * 6.28318, x = Math.cos(g), y = Math.sin(g); pos.push(...p.clone().addScaledVector(lw, x * w * sc).addScaledVector(lh, y * h * sc).toArray()); nor.push(...V().addScaledVector(lw, x / w).addScaledVector(lh, y / h).normalize().toArray()); if (de) del.push(de.x, de.y, de.z); }
      if (r) for (let j = 0; j < lat; j++) { const e = (r - 1) * lat + j, f = (r - 1) * lat + (j + 1) % lat; ix.push(e, f, e + lat, f, f + lat, e + lat); }
      r++;
    }
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute('normal', new THREE.Float32BufferAttribute(nor, 3)); if (D) g.setAttribute('del', new THREE.Float32BufferAttribute(del, 3)); g.setIndex(ix); return g;
  }
}
/* Suprafața moleculară (construire/microscop/suprafete.py): câte o geometrie pentru fiecare lanț, sau null dacă fișierul lipsește.
   Culoarea vârfului amestecă nuanța lanțului cu felul aminoacidului: hidrofob ocru, bazic albastru, acid roșu. */
const cacheS = new Map(), FEL = ['#b9a06a', '#a9b4c9', '#4f7dff', '#ff5b4f'].map(c => new THREE.Color(c));
const aduceSupr = id => { if (!cacheS.has(id)) cacheS.set(id, Promise.all([fetch('date/molecule/supr/index.json' + VERS).then(r => r.json()), fetch(`date/molecule/supr/${id}.bin${VERS}`).then(r => { if (!r.ok) throw new Error(id); return r.arrayBuffer(); })]).then(([I, b]) => ({ I: I[id], b })).catch(() => { cacheS.delete(id); return null; })); return cacheS.get(id); };
async function suprafete(M, id, sc, cul, amestec = .1) {
  const f = await aduceSupr(id); if (!f) return null; let q = 0; return f.I.map(([nv, nt], j) => { const l = M.lanturi[j], A = new Int16Array(f.b, q, nv * 5), T = new Uint16Array(f.b, q + nv * 10, nt * 3), P = new Float32Array(nv * 3), C = new Float32Array(nv * 3), D = l.d ? new Float32Array(nv * 3) : null, c0 = new THREE.Color(cul(l, j)), c = new THREE.Color(); q += nv * 10 + nt * 6; q += (4 - q % 4) % 4;
    for (let i = 0; i < nv; i++) { for (let k = 0; k < 3; k++) { P[i * 3 + k] = A[i * 5 + k] * .05 * sc; if (D) D[i * 3 + k] = l.d[A[i * 5 + 3] * 3 + k] * .1 * sc; } c.copy(c0).lerp(FEL[A[i * 5 + 4]], amestec * (A[i * 5 + 4] > 1 ? 1.2 : .6)).toArray(C, i * 3); }
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setAttribute('color', new THREE.BufferAttribute(C, 3)); if (D) g.setAttribute('del', new THREE.BufferAttribute(D, 3)); g.setIndex(new THREE.BufferAttribute(T, 1)); g.computeVertexNormals(); return g; });
}
/* Material pentru suprafață: tăiat de planul tz; în jurul punctului gol (x, y, z, rază) lipsește, ca ligandul să se vadă */
function matSupr(act, are, tz, gol, op = 1) {
  const m = mat('#ffffff', { op, varf: true, rim: .3, rough: .5, gran: .5, fr: 1.4, fata: true, capac: .34, tz }), v = m.onBeforeCompile;
  m.onBeforeCompile = p => { v(p); p.uniforms.gol = gol; p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nuniform vec4 gol;').replace('#include <clipping_planes_fragment>', '#include <clipping_planes_fragment>\n if(distance(vG,gol.xyz)<gol.w) discard;'); if (are) { p.uniforms.act = act; p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute vec3 del; uniform float act;').replace('#include <begin_vertex>', 'vec3 transformed=position+del*(1.-act);'); } };
  m.customProgramCacheKey = () => 'su' + are; return m;
}
/* Material de panglică cu trecere între forma activă (1) și cea inactivă (0). */
function matPanglica(c, act, are, op = 1, tz = null) {
  const m = mat(c, { rim: .35, rough: .42, fata: true, op, gran: 0, tz }); const vechi = m.onBeforeCompile;
  m.onBeforeCompile = p => { vechi(p); if (!are) return; p.uniforms.act = act; p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute vec3 del; uniform float act;').replace('#include <begin_vertex>', 'vec3 transformed=position+del*(1.-act);'); };
  m.customProgramCacheKey = () => 'pg' + are + (op < 1); return m;
}
/* Liganzi și resturi: bile și bețe */
export function bile(at, leg, sc, { r = .42, b = .17, carbon = '#c9d2e6', d = 2, c0 = V() } = {}) {
  const gr = new THREE.Group(), pe = {}, P = at.map(a => V(a[1], a[2], a[3]).multiplyScalar(.1).sub(c0).multiplyScalar(sc));
  at.forEach((a, i) => { const s = sfera(d), k = (a[0] === 'C' ? r * .92 : r) * sc; s.scale(k, k, k); s.translate(P[i].x, P[i].y, P[i].z); (pe[a[0]] ??= []).push(s); });
  for (const e in pe) gr.add(mesa(uneste(pe[e]), mat(e === 'C' ? carbon : EL[e] || '#ddd', { rim: .3, rough: .35, gran: 0 })));
  if (leg.length) { const pc = {}; for (const [i, j] of leg) { const mij = P[i].clone().lerp(P[j], .5); (pc[at[i][0]] ??= []).push(tub([P[i], mij], b * sc, 7, {}, false)); (pc[at[j][0]] ??= []).push(tub([mij, P[j]], b * sc, 7, {}, false)); } for (const e in pc) gr.add(mesa(uneste(pc[e]), mat(e === 'C' ? carbon : EL[e] || '#ddd', { rim: .2, rough: .4 }))); }
  return gr;
}
const centru = at => at.reduce((s, a) => s.add(V(a[1], a[2], a[3])), V()).multiplyScalar(.1 / at.length);

/* Bistratul lipidic; se taie singur în fața proteinei, din orice unghi */
export function membrana(gros, sc, raza, ocupat, cul = CUL.lipid) {
  const cap = sfera(1); cap.scale(3.1, 3.1, 3.1); const coada = x => tub([V(x, -2, 0), V(x * 1.25, -gros * .3, .6), V(x * .9, -gros * .6, -.5), V(x * 1.2, -gros * .93, .3)], .75, 5);
  const gc = cap, gt = uneste([coada(1.5), coada(-1.5)]), P = [], rnd = sansa(4), pasul = MOBIL ? 9.2 : 8.2;
  for (let x = -raza; x <= raza; x += pasul) for (let z = -raza, k = 0; z <= raza; z += pasul * .866, k++) { const a = x + (k % 2) * pasul / 2 + rnd() - .5, b = z + rnd() - .5; if (Math.hypot(a, b) > raza || ocupat.some(p => (p[0] - a) ** 2 + (p[1] - b) ** 2 < 42)) continue; P.push([a, b, 1], [a + rnd(), b + rnd(), -1]); }
  const mc = mat(cul, { rim: .3, taiat: true, rough: .5 }), mt = mat('#c9b98a', { rim: .1, taiat: true, rough: .7 }), A = new Multe(gc, mc, P.length), B = new Multe(gt, mt, P.length), Qj = intre(SUS, V(0, -1, 0));
  P.forEach(([x, z, s], i) => { const p = V(x, s * gros, z).multiplyScalar(sc); A.pune(i, p, sc); B.pune(i, p, sc, s > 0 ? undefined : Qj); });
  const g = new THREE.Group(); g.add(A, B); g.taie = z => { mc.userData.u.tz.value = mt.userData.u.tz.value = z; }; return g;
}

/* Scena receptorului. p: {mol, ion:{nume,cul,dir}, med:{nume,efect}, efector, agonist} */
export async function scenaReceptor(p) {
  const M = await aduceMol(p.mol), g = new THREE.Group(), act = { value: 1 }, rnd = sansa(7);
  const lipsaG = !M.lanturi.some(l => l.rol === 'alfa'), eG = r => r === 'alfa' || r === 'beta' || r === 'gama';
  let y0 = 1e9, y1 = -1e9, rx = 0; for (const l of M.lanturi) for (let i = 0; i < l.ca.length; i += 3) { y0 = Math.min(y0, l.ca[i + 1]); y1 = Math.max(y1, l.ca[i + 1]); rx = Math.max(rx, Math.hypot(l.ca[i], l.ca[i + 2])); }
  y0 *= .1; y1 *= .1; rx *= .1; const inalt = Math.max(y1 - y0, rx * 1.5, 72), sc = 16.5 / inalt, mij = (y0 + y1) / 2;
  const corp = new THREE.Group(); corp.position.y = -mij * sc; g.add(corp);
  const total = M.lanturi.reduce((s, l) => s + l.nr.length, 0), sub = total > 2600 ? (MOBIL ? 2 : 3) : MOBIL ? 4 : 5;
  const prot = {}, roluri = [], tzs = { value: -1e6 }, tzp = { value: -1e6 }, gol = { value: new THREE.Vector4(0, 0, 0, 0) }, RC = [], supr = await suprafete(M, p.mol, sc, l => { if (!RC.includes(l.rol)) RC.push(l.rol); return ROLCUL[l.rol] || SUBCUL[RC.indexOf(l.rol) % SUBCUL.length]; }); for (const [jl, l] of M.lanturi.entries()) { const ge = panglica(l, sc, sub); if (!ge) continue; if (!roluri.includes(l.rol)) roluri.push(l.rol); const k = l.rol === 'alfa' ? 'a' : l.rol === 'beta' || l.rol === 'gama' ? 'bg' : l.rol === 'peptid' ? 'pep' : 'r', cu = ROLCUL[l.rol] || SUBCUL[roluri.indexOf(l.rol) % SUBCUL.length], me = mesa(ge, matPanglica(cu, act, !!l.d, 1, supr && k !== 'pep' && k !== 'bg' ? tzp : null)); me.frustumCulled = false; (prot[k] ??= new THREE.Group()).add(me); if (supr && k !== 'pep') { const x = mesa(supr[jl], matSupr(act, !!l.d, k === 'bg' ? { value: -1e6 } : tzs, gol, k === 'bg' ? .38 : 1)); x.frustumCulled = false; prot[k].add(x); } }
  if (!prot.r) prot.r = new THREE.Group(); for (const [k, x] of Object.entries(prot)) corp.add(rol(x, { r: 'rec', a: 'a', bg: 'bg', pep: 'lig' }[k]));
  const ocupat = []; for (const l of M.lanturi) if (!eG(l.rol)) for (let i = 0; i < l.ca.length; i += 3) if (Math.abs(l.ca[i + 1]) < (M.membrana + 4) * 10) ocupat.push([l.ca[i] * .1, l.ca[i + 2] * .1]);
  const raza = Math.min(MOBIL ? 120 : 165, Math.max(66, (MOBIL ? 12 : 17) / sc)), mb = M.id === 'ache-donepezil' ? null : membrana(M.membrana, sc, raza, ocupat); if (mb) { corp.add(rol(mb, 'mb')); mb.children.forEach(x => { x.userData.stins = .6; }); }
  /* liganzii din structură */
  const lig = M.liganzi.map(l => { const c = centru(l.at), gr = l.cod === 'PEP' ? prot.pep || new THREE.Group() : l.ion ? bile(l.at, [], sc, { r: 1.3 }) : bile(l.at, l.leg, sc, { r: .95, b: .42, carbon: /GABA|Glutamat|Glicină|Dopamină|Serotonină|Noradrenalină|Histamină|Retinal|Propionat|GTP|FAD|Na|L-asp/.test(l.nume) ? '#3fe0c5' : '#ff6f86' }); if (l.cod !== 'PEP') corp.add(rol(gr, 'lig erou')); const v = V(rnd() - .5, 0, rnd() - .5).normalize(); return { l, c, gr, de: v.multiplyScalar(26).add(V(0, M.membrana + 34 - c.y * .4, 0)) }; });
  const agon = lig.filter(x => !x.l.ion && !(p.med && x.l.nume === p.med.nume)), med = lig.filter(x => p.med && x.l.nume === p.med.nume), ioniS = lig.filter(x => x.l.ion);
  const tint = (med[0] || agon.find(x => x.l.contacte.length) || lig.find(x => !x.l.ion) || lig[0]);
  if (tint) gol.value.set(tint.c.x * sc, tint.c.y * sc, tint.c.z * sc, 6.4 * sc);
  const por = p.por || (M.tip === 'canal'), N = MOBIL ? 26 : 44, io = new Particule(N, p.ion?.cul || CUL.sodiu, 1.05); if (p.ion) corp.add(rol(io, 'rec'));
  const IP = Array.from({ length: N }, () => [rnd(), rnd() * 6.28, rnd()]);
  /* efectorul pentru proteina G */
  let ef = null, camp = null, gtp = null, gdp = null;
  if (!lipsaG) {
    const A = M.lanturi.find(l => l.rol === 'alfa'), ce = V(); for (let i = 0; i < A.ca.length; i += 3) ce.add(V(A.ca[i], A.ca[i + 1], A.ca[i + 2])); ce.multiplyScalar(.1 * sc * 3 / A.ca.length); prot.a.userData.c = ce;
    gdp = mesa(sfera(2), mat('#ff8f5a', { em: .5 }), ce, .34); gtp = mesa(uneste([0, 1, 2].map(i => muta(sfera(2), i * .5 - .5, 0, 0).scale(.6, .6, .6))), mat('#8dff6a', { em: .6 }), ce, .5); corp.add(rol(gdp, 'a'), rol(gtp, 'a'));
  }
  if (!lipsaG && p.efector !== 'niciunul') {
    const id = p.efector === 'canal-k' ? 'girk' : p.efector === 'plc' ? null : 'adenilat-ciclaza'; ef = new THREE.Group();
    if (id) try { const E = await aduceMol(id); for (const l of E.lanturi) if (!eG(l.rol)) { const ge = panglica(l, sc, 3); if (ge) ef.add(mesa(ge, mat('#6f9bd8', { rim: .3, fata: true }))); } } catch {}
    else ef.add(mesa(muta(sfera(3), 0, -M.membrana * sc - 1.5, 0, 1), mat('#6f9bd8', { rim: .5 }), null, V(2.1, 1.3, 1.5)));
    ef.position.x = p.efector === 'plc' ? -13.5 : -8.8; corp.add(rol(ef, 'ef')); camp = new Particule(30, p.efector === 'plc' ? '#ffb454' : '#7dff9a', .7); corp.add(rol(camp, 'ef'));
  }
  const mist = new THREE.Vector3();
  const eticFix = [];
  const nume = { r: M.titlu.split(' cu ')[0].split(' blocat')[0].split(' deschis')[0].split(' activ')[0].split(',')[0].split(' (')[0] };
  const yTop = Math.min(y1, 70) * sc;
  const scena = {
    grup: g, tinta: tint ? tint.c.clone().multiplyScalar(sc).add(corp.position) : V(), raport: sc / SCSIT, mol: M, sc, durata: !lipsaG ? 18 : 11, scara: 10 / sc, unit: 'Å',
    titlu: M.titlu, ceata: 7, vedere: lipsaG ? null : f => f > .58 && f < .9 ? [0, V(MOBIL ? (p.efector === 'plc' ? -5.6 : -3.4) : -2.4, -.6, 0), MOBIL ? (p.efector === 'plc' ? .72 : .84) : .95] : [0, V(), 1], erou: 'lig', nmax: 5, intro: !lipsaG ? 'Receptorul stă în membrană. Când se activează, cheamă proteina G de dedesubt.' : M.tip === 'canal' ? 'O proteină care străbate membrana, cu un canal prin mijloc.' : M.tip === 'transportor' ? 'O proteină din membrană care cară molecule dintr-o parte în alta.' : null,
    focus: f => lipsaG ? (f < .34 ? 'rec lig' : 'rec lig ion') : f < .33 ? 'rec lig' : f < .46 ? 'rec a bg' : f < .58 ? 'a' : f < .7 ? 'a bg' : f < .9 ? (p.efector === 'canal-k' ? 'bg ef' : 'a ef') : 'a bg', nota: `Structură reală, PDB ${M.pdb}` + (M.inactiv ? `; forma inactivă din PDB ${M.inactiv.pdb} (${M.inactiv.nota}).` : '.'),
    faze: p.faze || fazele(), fazeFara: p.med ? fazele(null) : null, etichete: () => eticFix, cameraY: 0,
    taie(z) { mb?.taie(z); tzs.value = z + 1.2; tzp.value = z + 1.2 - 6 * sc; }, pas(f, t, S) { pasul(f, t, S); },
  };
  const E = (pp, text, cls, r, imp = 2) => eticFix.push({ p: pp, text, cls, rol: r, imp });
  const off = corp.position;
  if (mb) E(V(raza * sc * .72, M.membrana * sc, -2).add(off), 'Membrana', 'sec', 'mb', 1);
  if (!lipsaG) { E(() => mist.copy(prot.a.userData.c).add(prot.a.position).add(off).clone(), 'Subunitatea ' + (p.familie || 'α'), 'av', 'a'); if (prot.bg) E(() => V(2.2, (y0 + 12) * sc, 0).add(prot.bg.position).add(off), 'βγ', 'vd', 'bg'); if (ef) E(() => ef.position.clone().add(V(p.efector === 'plc' ? -1.5 : 0, p.efector === 'plc' ? -M.membrana * sc - 1.5 : 1.6, p.efector === 'plc' ? 3 : 0)).add(off), p.efector === 'plc' ? 'Fosfolipaza C' : p.efector === 'canal-k' ? 'Canalul de potasiu GIRK' : 'Adenilat-ciclaza', 'cy', 'ef'); }
  E(V(2.6, lin(M.membrana * sc, yTop, .55), 1).add(off), nume.r, 'acc', 'rec');
  for (const x of [agon[0], med[0]]) if (x) E(() => x.gr.visible ? x.gr.position.clone().add(x.c.clone().multiplyScalar(sc)).add(off) : null, x.l.nume, x === med[0] ? 'av' : 'cy', 'lig', 5);
  if (p.ion) E(() => scena._flux > .1 ? V(1.1, -M.membrana * sc - 1.6, 0).add(off) : null, p.ion.nume, 'av', 'ion', 6);
  return scena;

  function fazele(m = p.med) {
    const a = art(agon[0]?.l.nume || p.agonist || 'Agonistul'), mn = m && art(m.nume);
    if (!lipsaG) { const e = p.efector === 'plc' ? 'Fosfolipaza C produce IP₃ și DAG, iar calciul crește' : p.efector === 'canal-k' ? 'βγ deschide canalul GIRK: potasiul iese, celula se hiperpolarizează' : p.familie === 'αi' ? 'αi inhibă adenilat-ciclaza: scade AMPc' : `${p.familie || 'αs'} activează adenilat-ciclaza: crește AMPc`; return [[0, `${a} se apropie de receptor`], [.13, `${a} se leagă în buzunarul receptorului`], [.22, M.inactiv?.deplasare ? `Receptorul își schimbă forma: helixul 6 se depărtează cu ${String(M.inactiv.deplasare).replace('.', ',')} Å` : 'Receptorul trece în forma activă'], [.33, 'Proteina G, cu GDP, se prinde de receptor'], [.46, 'GDP iese, GTP îi ia locul'], [.58, 'Subunitatea α se desparte de βγ'], [.7, e], [.9, 'α desface GTP în GDP și ciclul se reia']]; }
    if (M.tip === 'gpcr' && !m) return [[0, `Fără antagonist, buzunarul este liber pentru agonist`], [.45, 'Structura din imagine este forma blocată; forma activă, cu proteina G, se alege din listă sau din celelalte pagini']];
    if (M.tip === 'gpcr') return [[0, `${a} și ${mn ? jos(mn) : 'antagonistul'} caută același buzunar`], [.25, `${mn || a} ocupă buzunarul`], [.45, 'Receptorul rămâne inactiv, proteina G nu este chemată']];
    if (M.tip === 'transportor') return [[0, 'Substratul și sodiul se apropie'], [.25, m ? `${mn} ocupă situl central` : 'Substratul se leagă împreună cu sodiul'], [.5, m ? 'Transportorul este blocat, recaptarea se oprește' : 'Transportorul își schimbă deschiderea și eliberează în celulă']];
    if (M.tip === 'enzima') return [[0, 'Substratul se apropie de situl activ'], [.3, m ? `${mn} ocupă situl activ` : 'Substratul este transformat'], [.55, m ? 'Substratul nu mai încape, transmițătorul se păstrează' : 'Produșii pleacă']];
    if (m?.efect === 'inhiba') return [[0, `${a} și ${jos(mn)} caută același loc`], [.22, `${mn} ocupă locul, dar nu deschide canalul`], [.42, `${a} nu se mai poate lega, canalul rămâne închis`], [.65, `${p.ion?.nume || 'Ionii'} nu mai ${/^\d|Ioni/.test(p.ion?.nume || '') ? 'trec' : 'trece'}`]];
    const bl = m && m.efect === 'blocheaza';
    return [[0, p.voltaj ? 'Membrana este în repaus, canalul este închis' : `${a} se apropie de situri`], [.18, p.voltaj ? 'Membrana se depolarizează, senzorii de voltaj se mișcă' : `${a} se leagă`], [.34, bl ? `Canalul se deschide, dar ${jos(mn)} astupă porul` : M.inactiv ? 'Canalul se deschide' : 'Porul este deschis'], [.45, bl ? `Trec foarte puțini ioni` : `${p.ion?.nume || 'Ionii'} ${p.ion?.dir === 1 ? /⁺$/.test(p.ion?.nume) ? 'iese din celulă' : 'ies din celulă' : 'intră în celulă'}`], [.86, 'Canalul se închide']];
  }
  function pasul(f, t, S) {
    const conM = p.med ? S.med : 0, ocA = S.conc;
    const leagaA = !lipsaG ? clopot(.02, .14, .93, .99, f) : M.tip === 'canal' ? clopot(.02, .24, .84, .95, f) : pas(.02, .3, f) * (1 - pas(.94, 1, f));
    agon.forEach((x, i) => { const l = pas(0, 1, taie(leagaA * 1.25 - (i % 4) * .06)); const w = x.l.cod === 'PEP' || p.fix ? 1 : l; x.gr.position.copy(x.de).multiplyScalar(sc * (1 - w)); x.gr.position.x += Math.sin(t * 1.7 + i * 2) * .25 * (1 - w); x.gr.position.y += Math.cos(t * 1.3 + i) * .25 * (1 - w); x.gr.visible = x.l.cod === 'PEP' || p.fix || i < Math.max(.5, ocA * agon.length + .01); });
    if (p.med && prot.pep) prot.pep.visible = conM > .01;
    med.forEach(x => { const l = pas(0, 1, taie((f - .02) / .22)) * conM; x.gr.position.copy(x.de).multiplyScalar(sc * (1 - l)); x.gr.visible = conM > .01; });
    if (!lipsaG) {
      act.value = pas(.18, .3, f) * (1 - pas(.93, .99, f));
      const doc = pas(.3, .42, f), sep = pas(.57, .72, f), inap = pas(.92, 1, f), k = sep * (1 - inap);
      const vin = V(3.2, -2.2, 1.5).multiplyScalar((1 - doc) * 1.1);
      const ad = p.efector === 'canal-k' ? V(3.5, 0, 0) : V(-7.6, .8, 0), bd = p.efector === 'canal-k' ? V(-6.4, .8, .8) : V(4.4, .6, .5);
      prot.a.position.copy(vin).addScaledVector(ad, k); prot.bg?.position.copy(vin).addScaledVector(bd, k);
      const c = prot.a.userData.c; gdp.position.copy(c).add(prot.a.position).add(V(-3, -3, 2).multiplyScalar(pas(.45, .52, f) * (1 - inap))); gdp.visible = f < .54 || f > .93;
      gtp.position.copy(c).add(prot.a.position).add(V(3, -3, 2).multiplyScalar(1 - pas(.5, .57, f))); gtp.visible = f > .49 && f < .93;
      if (ef) { const on = clopot(.7, .76, .9, .95, f), inh = p.familie === 'αi' && p.efector !== 'canal-k'; ef.children.forEach(m => { m.material.emissiveIntensity = (inh ? .02 : .3 * on); m.material.color.set(inh && on > .3 ? '#7a5560' : '#6f9bd8'); }); for (let i = 0; i < 30; i++) { const u = (t * .45 + i / 30) % 1, da = inh ? (on < .3 && i % 2 === 0) : on > .2 && u < on; if (da) p.efector === 'canal-k' ? camp.pune(i, ef.position.x + Math.sin(i * 7) * .25, lin(-5, 5, u), Math.cos(i * 5) * .25) : camp.pune(i, ef.position.x + Math.sin(i * 9.1) * 2.6 * u, -M.membrana * sc - 3 - u * 4, Math.cos(i * 5.3) * 2.6 * u); else camp.ascunde(i); } }
    } else act.value = M.tip === 'canal' ? pas(.22, .38, f) * (1 - pas(.84, .93, f)) * ocA ** .3 : 1;
    if (p.ion) {
      const bl = p.med && /blocheaza|inhiba/.test(p.med.efect) ? 1 - .93 * conM : p.med ? .45 + .55 * conM : 1;
      const desc = M.tip === 'canal' ? clopot(.34, .42, .82, .88, f) * (p.voltaj ? 1 : ocA) * bl : M.tip === 'transportor' ? clopot(.3, .45, .95, 1, f) * bl : 0; scena._flux = desc;
      const dir = p.ion.dir === 1 ? 1 : -1, H = Math.min(y1, M.membrana + 38) * sc, J = -(M.membrana + 24) * sc, rp = p.raza_por || .22;
      for (let i = 0; i < N; i++) { const [a, b, c] = IP[i], trece = i / N < desc; const u = (t * .32 + a) % 1;
        if (trece) { const y = dir < 0 ? lin(H, J, u) : lin(J, H, u), l = Math.abs(y) < M.membrana * sc * 1.15 ? 0 : pas(M.membrana * sc * 1.15, Math.max(H, 4), Math.abs(y)); io.pune(i, Math.cos(b) * (rp + l * 2.6), y, Math.sin(b) * (rp + l * 2.6)); }
        else { const s = dir < 0 ? 1 : -1; io.pune(i, Math.cos(b + t * .12) * (3 + c * 6), s * (M.membrana * sc + 1.1 + a * 4.5 + Math.sin(t + b) * .3), Math.sin(b + t * .12) * (3 + c * 6)); } }
    }
  }
}

export const SCSIT = 1.02; /* unități pe Å la nivelul sitului */
/* Situl de legare: ligandul și resturile măsurate la mai puțin de 4,2 Å */
export async function scenaSit(p) {
  const M = await aduceMol(p.mol), g = new THREE.Group(), sc = SCSIT;
  const L = (p.med && M.liganzi.find(l => l.nume === p.med.nume)) || M.liganzi.find(l => l.contacte.length); if (!L) return null;
  const c = centru(L.at), pep = L.cod === 'PEP';
  /* panglica din jur, doar când lipsește peretele buzunarului */
  const SU = await aduceSupr(p.mol + '-sit'); if (!SU) for (const l of M.lanturi) {
    if (pep && l.rol === 'peptid') continue; const ok = l.nr.map((_, i) => Math.hypot(l.ca[i * 3] * .1 - c.x, l.ca[i * 3 + 1] * .1 - c.y, l.ca[i * 3 + 2] * .1 - c.z) < 17); if (!ok.includes(true)) continue;
    const f = a => l.nr.flatMap((_, i) => ok[i] ? [a(i)] : []), v3 = A => f(i => [A[i * 3], A[i * 3 + 1], A[i * 3 + 2]]).flat();
    const ge = panglica({ nr: f(i => l.nr[i]), ss: f(i => l.ss[i]).join(''), ca: v3(l.ca), o: v3(l.o) }, sc, 6); if (ge) { ge.translate(-c.x * sc, -c.y * sc, -c.z * sc); g.add(mesa(ge, mat(ROLCUL[l.rol] || '#8f7ce0', { op: .2, rim: .5, fata: true }))); }
  }
  /* peretele buzunarului: suprafața proteinei din jurul ligandului, deschisă spre privire */
  const tzb = { value: -1e6 }; if (SU) { let q = 0; for (const [nume, nv, nt] of SU.I) { const A = new Int16Array(SU.b, q, nv * 5), T = new Uint16Array(SU.b, q + nv * 10, nt * 3); q += nv * 10 + nt * 6; q += (4 - q % 4) % 4; if (nume !== L.nume) continue; const P = new Float32Array(nv * 3), C = new Float32Array(nv * 3), k = new THREE.Color(), at = L.at.map(a => V(a[1], a[2], a[3]).multiplyScalar(.1)), v = V(); for (let i = 0; i < nv; i++) { v.set(A[i * 5], A[i * 5 + 1], A[i * 5 + 2]).multiplyScalar(.05); const d = Math.min(...at.map(a => a.distanceTo(v))); v.sub(c).multiplyScalar(sc).toArray(P, i * 3); k.set(ROLCUL[M.lanturi[A[i * 5 + 3]].rol] || '#8f7ce0').lerp(FEL[A[i * 5 + 4]], .72).multiplyScalar(lin(1, .16, pas(4.5, 9, d))).toArray(C, i * 3); }
    const G = new THREE.BufferGeometry(); G.setAttribute('position', new THREE.BufferAttribute(P, 3)); G.setAttribute('color', new THREE.BufferAttribute(C, 3)); G.setIndex(new THREE.BufferAttribute(T, 1)); G.computeVertexNormals(); g.add(rol(mesa(G, mat('#ffffff', { varf: true, fata: true, rim: .25, rough: .42, gran: .3, fr: 1, tz: tzb })), 'per'));  g.children[g.children.length - 1].userData.stins = .45; } }
  const lg = bile(L.at, L.leg, sc, { r: pep ? .3 : .42, b: .19, carbon: '#ff8fa0', d: 3, c0: c }); g.add(rol(lg, '*'));
  const et = [], R = [], lin3 = [];
  const cts = pep ? L.contacte.slice(0, 10) : L.contacte;
  cts.forEach((k, i) => {
    const r = bile(k.at, k.leg, sc, { r: .27, b: .13, carbon: '#a9a2d8', c0: c }); g.add(rol(r, k.polar.length ? 'pol' : 'hid')); const m = centru(k.at).sub(c).multiplyScalar(sc); r.children.forEach(x => { x.material.transparent = true; });
    R.push({ r, m }); et.push({ p: () => m, text: k.r.replace(/^([A-Z][a-z]+)(\d+)$/, '$1 $2') + (k.polar.length ? ` · ${String(k.polar[0][2]).replace('.', ',')} Å` : ''), cls: k.polar.length ? 'cy' : 'sec', imp: k.polar.length ? 2 : i < 4 ? 1 : 0, rol: k.polar.length ? 'pol' : 'hid' });
    for (const [a, b] of k.polar) { const A = V(...k.at[a].slice(1)).multiplyScalar(.1).sub(c).multiplyScalar(sc), B = V(...L.at[b].slice(1)).multiplyScalar(.1).sub(c).multiplyScalar(sc), n = 7, G = []; for (let j = 0; j < n; j++) G.push(tub([A.clone().lerp(B, (j + .2) / n), A.clone().lerp(B, (j + .75) / n)], .05, 6)); const l = mesa(uneste(G), mat('#5ff2ff', { em: 1 })); g.add(rol(l, 'pol')); lin3.push(l); }
  });
  et.unshift({ p: () => lg.position, text: L.nume, cls: 'av', imp: 3, rol: '*' });
  const din = V(0, 9, 5);
  const pol = cts.filter(k => k.polar.length).map(k => k.r);
  return { grup: g, tinta: null, raport: 1, ceata: 9, nmax: 5, focus: f => '* ' + (f < .3 ? 'per' : f < .62 ? (pol.length ? 'pol' : 'hid') : 'hid'), taie(z) { tzb.value = z + 1.2 + .6 * sc; }, durata: 10, scara: 10 / sc, unit: 'Å', titlu: `Situl de legare: ${L.nume}`, mol: M,
    nota: `Pozițiile atomilor și distanțele sunt măsurate în PDB ${M.pdb}. Liniile punctate unesc atomi polari aflați la cel mult 3,6 Å; hidrogenii nu sunt vizibili în structură. Peretele buzunarului este colorat după aminoacizi: ocru hidrofob, albastru bazic, roșu acid.`,
    faze: [[0, `${art(L.nume)} intră în buzunar`], [.3, pol.length ? `Se formează legături polare cu ${pol.slice(0, 4).join(', ')}` : 'Contactele sunt mai ales hidrofobe'], [.62, `${L.contacte.length === 16 ? 'Cel puțin 16' : L.contacte.length} aminoacizi îl ating și îl țin pe loc`]],
    etichete: () => et, pas(f, t) { const l = pas(.02, .28, f) * (1 - pas(.95, 1, f)); lg.position.copy(din).multiplyScalar(1 - l); lg.rotation.set((1 - l) * 2, (1 - l) * 3, 0); lin3.forEach((x, i) => { x.visible = f > .3 + i * .03 && f < .95; }); R.forEach(({ r }, i) => { const o = pas(.2 + i * .02, .3 + i * .02, f); r.children.forEach(m => { m.material.emissiveIntensity = .25 * clopot(.3 + i * .02, .36 + i * .02, .5 + i * .02, .6 + i * .02, f); }); }); },
  };
}
