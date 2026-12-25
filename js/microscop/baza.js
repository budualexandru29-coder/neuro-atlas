/* Unelte comune pentru scenele microscopului: materiale, forme organice, tuburi, particule. */
import * as THREE from 'three';
export { THREE };
export const V = (x = 0, y = 0, z = 0) => new THREE.Vector3(x, y, z);
export const MOBIL = matchMedia('(pointer:coarse),(max-width:820px)').matches;
export const lin = (a, b, t) => a + (b - a) * t;
export const taie = (x, a = 0, b = 1) => Math.min(b, Math.max(a, x));
export const pas = (a, b, x) => { const t = taie((x - a) / (b - a)); return t * t * (3 - 2 * t); };
/* clopot: urcă între a și b, stă, coboară între c și d */
/* articolul hotărât pentru nume de substanțe: Glutamat → Glutamatul, Dopamină → Dopamina */
export const art = n => { if (/^(Peptidul|Agonistul)/.test(n)) return n; if (/ \(agonist\)$/.test(n)) return 'Agonistul ' + jos(n.slice(0, -10)); if (n === 'Anestezic local') return 'Anestezicul local'; n = n.replace(/ \(.*\)$/, ''); const m = /^(Analog|Agonist|Modulator|Retinal)(.*)/.exec(n); if (m) return m[1] + 'ul' + m[2]; const [, a, r] = /^(.*?)( \(.*)?$/.exec(n); return (/^(GABA|DAMGO|CGRP|FAD|PIP)|[\d⁺⁻]$|ul$|[a-z]a$/.test(a) ? a : a.replace(/ă$/, 'a').replace(/([bcdfglmnprstvxz])$/, '$1ul')) + (r || ''); };
/* numele în mijlocul propoziției: „noradrenalina”, dar „GABA” și „S-ketamina” rămân neschimbate */
export const jos = n => /^[A-Z][a-zăâîșț]/.test(n) ? n[0].toLowerCase() + n.slice(1) : n;
export const clopot = (a, b, c, d, x) => pas(a, b, x) * (1 - pas(c, d, x));
export function sansa(s = 1) { return () => { s |= 0; s = s + 0x6D2B79F5 | 0; let t = Math.imul(s ^ s >>> 15, 1 | s); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }

export const CUL = { neuron: '#d9c8ff', dendrita: '#a99be8', axon: '#8fd3ff', soma: '#e8dcff', nucleu: '#6b4fd0', mielina: '#f1e6cf', glie: '#6fcf9a', astro: '#58c9a4', oligo: '#e0c37e', micro: '#e58fa0', vas: '#d9574f', sange: '#c73a3a', calciu: '#ffb454', sodiu: '#ffd75e', potasiu: '#b48cff', clor: '#6fe39a', presin: '#8f7ce0', postsin: '#e08fb4', vez: '#d8f3ff', receptor: '#ff8fb8', canal: '#ffb454', transp: '#5cc8a0', mito: '#d77b52', psd: '#7a2f55', med: '#ff5d73', placa: '#d99a3c', tau: '#ff7a3d', os: '#e8dcc4', lipid: '#4d5a86', lew: '#c2416b', imun: '#ff6b57' };

/* fer: [x, y, z0, r] = fereastră decupată spre poziția de pornire a camerei (PRIV), dincolo de adâncimea z0, pe raza r, prin care se vede interiorul celulei. */
/* Material organic comun: relief fin în spațiul obiectului (gran), pete de densitate, margine luminoasă și tăiere în fața privirii (taiat).
   capac: interiorul văzut prin tăietură primește culoare plină, ca o secțiune, altfel este peretele din spate, luminat. */
const ZG = `float h3(vec3 p){p=fract(p*.3183099+vec3(.11,.17,.13));p*=17.;return fract(p.x*p.y*p.z*(p.x+p.y+p.z));}
float zg3(vec3 x){vec3 i=floor(x),f=fract(x);f=f*f*(3.-2.*f);return mix(mix(mix(h3(i),h3(i+vec3(1,0,0)),f.x),mix(h3(i+vec3(0,1,0)),h3(i+vec3(1,1,0)),f.x),f.y),mix(mix(h3(i+vec3(0,0,1)),h3(i+vec3(1,0,1)),f.x),mix(h3(i+vec3(0,1,1)),h3(i+vec3(1,1,1)),f.x),f.y),f.z);}`;
export function mat(c, { op = 1, rim = .55, em = 0, rough = .55, fata = false, taiat = false, varf = false, gran = .45, fr = 3.2, capac = null, tz = null, fer = null } = {}) {
  const m = new THREE.MeshStandardMaterial({ color: c, roughness: rough, metalness: 0, transparent: op < 1, opacity: op, depthWrite: op > .6, side: fata || capac !== null || fer ? THREE.DoubleSide : THREE.FrontSide, emissive: c, emissiveIntensity: em, vertexColors: varf });
  m.userData.u = { rim: { value: rim }, tz: tz || { value: taiat ? 0 : -1e6 }, gran: { value: gran }, gfr: { value: fr }, cap: { value: capac ?? (fer ? .62 : 0) }, fer: { value: new THREE.Vector4(...(fer || [0, 0, 0, 0])) }, st: { value: 0 } };
  m.onBeforeCompile = p => {
    Object.assign(p.uniforms, m.userData.u);
    p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nvarying vec3 vG; varying float vK;').replace('#include <project_vertex>', '#include <project_vertex>\n vG=transformed; vK=length(modelViewMatrix[0].xyz);\n#ifdef USE_INSTANCING\n vG=(instanceMatrix*vec4(transformed,1.)).xyz;\n#endif');
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nvarying vec3 vG; varying float vK; uniform float rim,tz,gran,gfr,cap,st; uniform vec4 fer; float gH;\n' + ZG)
      .replace('#include <clipping_planes_fragment>', '#include <clipping_planes_fragment>\n if(tz>-1e5 && vViewPosition.z<tz) discard;\n if(fer.w>0.){ vec3 dv=vG-vec3(fer.xy,0.); float hv=dot(dv,vec3(.471,.14,.871)); if(hv>fer.z&&length(dv-hv*vec3(.471,.14,.871))<fer.w) discard; }')
      .replace('#include <color_fragment>', `#include <color_fragment>\n gH=.5; if(gran>0.){ vec3 q=vG*gfr; gH=zg3(q)*.65+zg3(q*2.7+7.)*.35; diffuseColor.rgb*=1.+(gH-.5)*.5*gran; }`)
      .replace('#include <normal_fragment_maps>', `#include <normal_fragment_maps>
 if(gran>0.){ vec3 dx=dFdx(-vViewPosition),dy=dFdy(-vViewPosition); float h=gH*.16*gran/gfr*vK; vec3 r1=cross(dy,normal),r2=cross(normal,dx); float dt=dot(dx,r1); vec3 gr=sign(dt)*(dFdx(h)*r1+dFdy(h)*r2); normal=normalize(max(abs(dt),1e-9)*normal-gr*1.6); }`)
      .replace('#include <opaque_fragment>', `#include <opaque_fragment>
 float fr=pow(1.-min(1.,abs(dot(normalize(normal),normalize(vViewPosition)))),2.4);
 gl_FragColor.rgb+=mix(diffuseColor.rgb,vec3(1.),.35)*fr*rim;
 if(cap>0.&&!gl_FrontFacing){ gl_FragColor.rgb=diffuseColor.rgb*cap*(.8+.4*gH); }
 /* st: cât de stinsă este forma când povestea se uită în altă parte */ if(st>0.) gl_FragColor.rgb=mix(gl_FragColor.rgb,vec3(.085,.115,.215)*(.3+1.5*dot(gl_FragColor.rgb,vec3(.3,.55,.15))),st);
 ${op < 1 ? 'gl_FragColor.a=min(1.,opacity+fr*.75*step(.001,opacity))*(1.-.45*st);' : ''}`);
  };
  m.customProgramCacheKey = () => 'org' + (op < 1);
  return m;
}
/* rolul unei forme în poveste; scena spune prin focus(f) ce roluri sunt în lumină la pasul curent */
export const rol = (o, r) => { o.userData.rol = r; return o; };
export const fir = (c, op = 1) => new THREE.LineBasicMaterial({ color: c, transparent: true, opacity: op });
export const mesa = (g, m, p, s) => { const x = new THREE.Mesh(g, m); if (p) x.position.copy(p); if (s) typeof s === 'number' ? x.scale.setScalar(s) : x.scale.copy(s); return x; };

/* zgomot ieftin și neted, pentru suprafețe organice */
export const zg = (x, y, z) => (Math.sin(x * 1.7 + Math.sin(y * 1.3 + 1.1) * 1.3) + Math.sin(y * 1.9 + Math.sin(z * 1.5 + 2.3) * 1.2) + Math.sin(z * 1.6 + Math.sin(x * 1.4 + .7) * 1.4)) / 3;
const ico = {};
export function sfera(d = 3) {
  if (ico[d]) return ico[d].clone();
  const f = (1 + 5 ** .5) / 2; let v = [[-1, f, 0], [1, f, 0], [-1, -f, 0], [1, -f, 0], [0, -1, f], [0, 1, f], [0, -1, -f], [0, 1, -f], [f, 0, -1], [f, 0, 1], [-f, 0, -1], [-f, 0, 1]].map(p => V(...p).normalize());
  let t = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]];
  for (let k = 0; k < d; k++) { const m = {}, n = []; const mij = (a, b) => m[a < b ? a + '_' + b : b + '_' + a] ??= v.push(v[a].clone().add(v[b]).normalize()) - 1; for (const [a, b, c] of t) { const x = mij(a, b), y = mij(b, c), z = mij(c, a); n.push([a, x, z], [b, y, x], [c, z, y], [x, y, z]); } t = n; }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(v.flatMap(p => p.toArray()), 3)); g.setIndex(t.flat()); g.computeVertexNormals();
  return (ico[d] = g).clone();
}
export function organic(g, amp = .1, fr = 1, s = 0) {
  const p = g.attributes.position, n = g.attributes.normal;
  for (let i = 0; i < p.count; i++) { const x = p.getX(i), y = p.getY(i), z = p.getZ(i), a = amp * (zg(x * fr + s, y * fr + s * 2, z * fr - s) + .4 * zg(x * fr * 2.7 - s, y * fr * 2.7, z * fr * 2.7 + s)); p.setXYZ(i, x + n.getX(i) * a, y + n.getY(i) * a, z + n.getZ(i) * a); }
  g.computeVertexNormals(); return g;
}
export const celula = (r, amp = .12, fr = 1.2, s = 0, d = 3) => { const g = sfera(d); organic(g, amp, fr, s); g.scale(r, r, r); return g; };

/* tub cu rază variabilă, cu cadre transportate paralel. extra: {nume: [valoare pe punct]} devine atribut */
export function tub(P, R, lat = 8, extra = {}, capete = true) {
  const n = P.length, pos = [], nor = [], ix = [], ex = Object.fromEntries(Object.keys(extra).map(k => [k, []]));
  const r = i => typeof R === 'number' ? R : R[i];
  let u = null; const t = V(), b = V(), v = V();
  for (let i = 0; i < n; i++) {
    t.subVectors(P[Math.min(n - 1, i + 1)], P[Math.max(0, i - 1)]).normalize();
    if (!u) u = Math.abs(t.y) < .9 ? V(0, 1, 0).cross(t).normalize() : V(1, 0, 0).cross(t).normalize(); else u.addScaledVector(t, -u.dot(t)).normalize();
    b.crossVectors(t, u);
    for (let k = 0; k < lat; k++) { const a = k / lat * 6.28318; v.copy(u).multiplyScalar(Math.cos(a)).addScaledVector(b, Math.sin(a)); nor.push(v.x, v.y, v.z); pos.push(P[i].x + v.x * r(i), P[i].y + v.y * r(i), P[i].z + v.z * r(i)); for (const q in ex) ex[q].push(extra[q][i]); }
    if (i) for (let k = 0; k < lat; k++) { const a = (i - 1) * lat + k, c = (i - 1) * lat + (k + 1) % lat; ix.push(a, c, a + lat, c, c + lat, a + lat); }
  }
  if (capete) for (const [i, s] of [[0, -1], [n - 1, 1]]) { const c = pos.length / 3; t.subVectors(P[Math.min(n - 1, i + 1)], P[Math.max(0, i - 1)]).normalize().multiplyScalar(s); pos.push(P[i].x + t.x * r(i) * .6, P[i].y + t.y * r(i) * .6, P[i].z + t.z * r(i) * .6); nor.push(t.x, t.y, t.z); for (const q in ex) ex[q].push(extra[q][i]); for (let k = 0; k < lat; k++) { const a = i * lat + k, d = i * lat + (k + 1) % lat; s > 0 ? ix.push(a, d, c) : ix.push(d, a, c); } }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute('normal', new THREE.Float32BufferAttribute(nor, 3)); for (const q in ex) g.setAttribute(q, new THREE.Float32BufferAttribute(ex[q], 1)); g.setIndex(ix); return g;
}
export const curba = (P, n = 40) => new THREE.CatmullRomCurve3(P).getPoints(n);

export function uneste(L) {
  L = L.map(g => g.index ? g : (g.setIndex([...Array(g.attributes.position.count).keys()]), g)); const o = new THREE.BufferGeometry(), ix = [];
  for (const k of Object.keys(L[0].attributes).filter(k => L.every(g => g.attributes[k]))) { const s = L[0].attributes[k].itemSize, a = new Float32Array(L.reduce((x, g) => x + g.attributes[k].array.length, 0)); let q = 0; for (const g of L) { a.set(g.attributes[k].array, q); q += g.attributes[k].array.length; } o.setAttribute(k, new THREE.BufferAttribute(a, s)); }
  let q = 0; for (const g of L) { for (const i of g.index.array) ix.push(i + q); q += g.attributes.position.count; } o.setIndex(ix); return o;
}
export const muta = (g, x = 0, y = 0, z = 0, s = 1) => { if (s !== 1) g.scale(s, s, s); g.translate(x, y, z); return g; };
export const vopseste = (g, c) => { const k = new THREE.Color(c), n = g.attributes.position.count, a = new Float32Array(n * 3); for (let i = 0; i < n; i++) k.toArray(a, i * 3); g.setAttribute('color', new THREE.BufferAttribute(a, 3)); return g; };

/* Instanțe: pune(i, poziție, scară, rotație) */
const M4 = new THREE.Matrix4(), Q0 = new THREE.Quaternion(), S1 = V();
export class Multe extends THREE.InstancedMesh {
  constructor(g, m, n) { super(g, m, n); this.frustumCulled = false; for (let i = 0; i < n; i++) this.pune(i, V(), 0); }
  pune(i, p, s = 1, q = Q0) { S1.setScalar(Math.max(s, 1e-5)); this.setMatrixAt(i, M4.compose(p, q, S1)); this.instanceMatrix.needsUpdate = true; }
  culoare(i, c) { this.setColorAt(i, c.isColor ? c : new THREE.Color(c)); this.instanceColor.needsUpdate = true; }
}
export const intre = (a, b) => new THREE.Quaternion().setFromUnitVectors(a, b);
export const PRIV = V(.471, .14, .871);
export const SUS = V(0, 1, 0);

/* particule luminoase: ioni, transmițător */
let tx = null;
function punct() { if (tx) return tx; const c = document.createElement('canvas'); c.width = c.height = 64; const x = c.getContext('2d'), g = x.createRadialGradient(32, 32, 0, 32, 32, 32); g.addColorStop(0, '#fff'); g.addColorStop(.32, 'rgba(255,255,255,.95)'); g.addColorStop(.45, 'rgba(255,255,255,.35)'); g.addColorStop(1, 'rgba(255,255,255,0)'); x.fillStyle = g; x.fillRect(0, 0, 64, 64); return (tx = new THREE.CanvasTexture(c)); }
export class Particule extends THREE.Points {
  constructor(n, c, marime = .5) {
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(n * 3).fill(1e6), 3));
    super(g, new THREE.PointsMaterial({ color: c, size: marime, map: punct(), transparent: true, depthWrite: false, sizeAttenuation: true })); this.n = n; this.marime = marime; this.frustumCulled = false;
  }
  pune(i, x, y, z) { this.geometry.attributes.position.setXYZ(i, x, y, z); this.geometry.attributes.position.needsUpdate = true; }
  ascunde(i) { this.pune(i, 1e6, 0, 0); }
}
export function lumini(s) { s.add(new THREE.HemisphereLight('#e6ecff', '#241a38', 1.15)); const a = new THREE.DirectionalLight('#fff6ea', 2.3); a.position.set(-6, 9, 10); const b = new THREE.DirectionalLight('#7fa8ff', .9); b.position.set(8, -4, -6); s.add(a, b); }
export function arunca(o) { o.traverse(x => { x.geometry?.dispose(); [].concat(x.material || []).forEach(m => m.dispose()); }); }
