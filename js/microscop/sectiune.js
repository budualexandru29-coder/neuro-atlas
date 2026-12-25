/* Secțiunea prin membrane: un plan fix taie celulele, iar pe muchia tăiată se vede bistratul lipidic.
   Aici stau materialul de membrană, panglica bistratului, vezicula care se deschide și proteinele mici din Protein Data Bank. */
import { THREE, V, mat, mesa, Multe, sfera, tub, uneste, sansa, organic } from './baza.js';
import { VERS } from './molecule.js';

/* K: ce au în comun toate materialele unei scene tăiate: pl = normala planului și distanța lui, por = porii de fuziune (x, z, raza), yp = fața externă a membranei presinaptice */
export const sectiune = (n, c, yp) => ({ pl: { value: new THREE.Vector4(n.x, n.y, n.z, c) }, por: { value: Array.from({ length: 7 }, () => V(0, 1e3, 0)) }, yp: { value: yp } });
const CAP = 'uniform vec4 pl; uniform vec3 por[7]; uniform float yp,tip,lp; uniform vec3 ec; uniform vec4 ev;\n';
const TAIE = `
 float dpl=pl.w>1e4?0.:pl.w-dot(pl.xyz,vG); if(dpl<-.004) discard;
 if(tip>.5&&tip<1.5&&abs(vG.y-yp)<.6){ for(int i=0;i<7;i++) if(por[i].z>0.&&distance(vG.xz,por[i].xy)<por[i].z) discard; }
 if(tip>1.5&&vG.y<yp) discard;`;
/* tip: 0 membrană simplă, 1 membrana presinaptică (are pori), 2 veziculă. lp: desimea capetelor lipidice. adanc: cât de repede se întunecă interiorul în spatele planului */
export function matMem(c, K, { tip = 0, lp = 95, adanc = 7, umbra = .8, baza = null, ...o } = {}) {
  const m = baza || mat(c, { rim: .22, rough: .46, fata: true, gran: .35, fr: 1.1, ...o }), v = m.onBeforeCompile, k0 = m.customProgramCacheKey(), U = { pl: K.pl, por: K.por, yp: K.yp, tip: { value: tip }, lp: { value: lp }, ad: { value: new THREE.Vector2(adanc, umbra) }, ec: { value: new THREE.Color('#ffb347') }, ev: { value: new THREE.Vector4(0, 0, 0, 0) } };
  m.userData.k = U; m.onBeforeCompile = p => {
    v(p); Object.assign(p.uniforms, U);
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nuniform vec2 ad;\n' + CAP).replace('#include <clipping_planes_fragment>', '#include <clipping_planes_fragment>' + TAIE)
      /* capetele lipidelor: un relief foarte fin, care dispare când ar fi mai mic decât un pixel */
      .replace('#include <normal_fragment_maps>', `#include <normal_fragment_maps>
 float lh=0.; if(lp>0.){ vec3 q=vG*lp; q+=2.4*sin(q.yzx*.21+1.3*sin(q.zxy*.13)); float a=1.-smoothstep(.7,2.1,length(fwidth(q))); if(a>0.){ lh=(cos(q.x)+cos(q.y)+cos(q.z))*.333*a; vec3 dx=dFdx(-vViewPosition),dy=dFdy(-vViewPosition),r1=cross(dy,normal),r2=cross(normal,dx); float h=lh*vK/lp*.85,dt=dot(dx,r1); normal=normalize(max(abs(dt),1e-9)*normal-sign(dt)*(dFdx(h)*r1+dFdy(h)*r2)); diffuseColor.rgb*=1.+lh*.22; } }`)
      .replace('#include <opaque_fragment>', '#include <opaque_fragment>\n gl_FragColor.rgb*=1.-ad.y*(1.-exp(-max(dpl,0.)/ad.x*2.2)); if(!gl_FrontFacing) gl_FragColor.rgb*=.72;\n if(ev.w>0.) gl_FragColor.rgb+=ec*ev.w*exp(-distance(vG,ev.xyz)*.55)*(.45+.55*max(0.,normal.z));');
  };
  m.customProgramCacheKey = () => 'mem' + k0; return m;
}

/* muchia tăiată: conturul unei suprafețe în planul dat, ca linii ordonate */
export function contur(geo, n, c, pasul = .07) {
  const P = geo.attributes.position.array, N = geo.attributes.normal.array, C = geo.attributes.color?.array, I = geo.index.array, D = new Float32Array(P.length / 3), pt = new Map(), leg = []; for (let i = 0; i < D.length; i++) D[i] = P[i * 3] * n.x + P[i * 3 + 1] * n.y + P[i * 3 + 2] * n.z - c || 1e-7;
  const Q = [], punct = (a, b) => { if (a > b) [a, b] = [b, a]; const k = a * 2097152 + b; let i = pt.get(k); if (i === undefined) { const u = D[a] / (D[a] - D[b]), f = (A, j) => A[a * 3 + j] + (A[b * 3 + j] - A[a * 3 + j]) * u; i = Q.length; pt.set(k, i); Q.push({ p: V(f(P, 0), f(P, 1), f(P, 2)), n: V(f(N, 0), f(N, 1), f(N, 2)), c: C && [C[a * 3], C[a * 3 + 1], C[a * 3 + 2]] }); leg.push([]); } return i; };
  for (let t = 0; t < I.length; t += 3) { const a = I[t], b = I[t + 1], d = I[t + 2], sa = D[a] > 0, sb = D[b] > 0, sd = D[d] > 0; if (sa === sb && sb === sd) continue; const e = []; if (sa !== sb) e.push(punct(a, b)); if (sb !== sd) e.push(punct(b, d)); if (sd !== sa) e.push(punct(d, a)); leg[e[0]].push(e[1]); leg[e[1]].push(e[0]); }
  const vaz = new Uint8Array(Q.length), L = []; const merg = i0 => { const l = [i0]; vaz[i0] = 1; for (let i = i0; ;) { const j = leg[i].find(x => !vaz[x]); if (j === undefined) break; vaz[j] = 1; l.push(j); i = j; } return l; };
  for (let i = 0; i < Q.length; i++) if (!vaz[i] && leg[i].length === 1) L.push([merg(i), false]); for (let i = 0; i < Q.length; i++) if (!vaz[i]) L.push([merg(i), true]);
  return L.filter(([l]) => l.length > 5).map(([l, inchis]) => { let R = l.map(i => Q[i]); if (inchis) R.push(R[0]);
    for (let k = 0; k < 3; k++) R = R.map((q, i) => i && i < R.length - 1 ? { ...q, p: q.p.clone().multiplyScalar(2).add(R[i - 1].p).add(R[i + 1].p).multiplyScalar(.25) } : q);
    const O = [R[0]]; let r = 0; for (let i = 1; i < R.length; i++) { const a = R[i - 1], b = R[i], d = a.p.distanceTo(b.p); while (r + d >= pasul * O.length) { const u = (pasul * O.length - r) / d; O.push({ p: a.p.clone().lerp(b.p, u), n: a.n, c: a.c }); } r += d; } return O; }).filter(l => l.length > 6);
}
/* panglica bistratului de-a lungul contururilor; gr = grosimea, spre interiorul celulei */
export function bistrat(L, n, gr) {
  const pos = [], rb = [], col = [], ix = [], t = V(), e = V(); for (const l of L) { let s = 0; const T = l.map((_, i) => e.clone().crossVectors(n, t.subVectors(l[Math.min(l.length - 1, i + 1)].p, l[Math.max(0, i - 1)].p).normalize()).normalize()); for (let i = 0; i < l.length; i++) s += T[i].dot(l[i].n); s = s > 0 ? -1 : 1; let q = 0;
    for (let i = 0; i < l.length; i++) { if (i) q += l[i].p.distanceTo(l[i - 1].p); for (const v of [0, 1]) { pos.push(l[i].p.x + T[i].x * s * gr * v, l[i].p.y + T[i].y * s * gr * v, l[i].p.z + T[i].z * s * gr * v); rb.push(q, v); if (l[i].c) col.push(...l[i].c); } if (i) { const b = pos.length / 3 - 4; ix.push(b, b + 1, b + 2, b + 1, b + 3, b + 2); } } }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute('rb', new THREE.Float32BufferAttribute(rb, 2)); g.setAttribute('normal', new THREE.Float32BufferAttribute(Array.from({ length: pos.length / 3 }, () => [n.x, n.y, n.z]).flat(), 3)); if (col.length) g.setAttribute('color', new THREE.Float32BufferAttribute(col, 3)); g.setIndex(ix); return g;
}
/* inelul de bistrat al unei vezicule tăiate prin mijloc, de rază 1; planul lui privește spre n */
export function inel(n, gr) { const l = []; for (let i = 0; i <= 72; i++) { const a = i / 72 * 6.28318, u = V(Math.cos(a), Math.sin(a), 0); l.push({ p: u, n: u }); } const g = bistrat([l], V(0, 0, 1), gr); g.applyQuaternion(new THREE.Quaternion().setFromUnitVectors(V(0, 0, 1), n)); return g; }
/* materialul panglicii: două rânduri de capete rotunde, cozile între ele. sc = câte unități are un pas al atributului rb.x */
export function matBistrat(c, K, gr, { tip = 0, sc = 1, varf = false, tare = 1, tz = null } = {}) {
  const m = mat(c, { rim: 0, gran: 0, fata: true, varf, rough: .9, tz }), v = m.onBeforeCompile, U = { pl: K.pl, por: K.por, yp: K.yp, tip: { value: tip }, lp: { value: 0 }, ec: { value: new THREE.Color() }, ev: { value: new THREE.Vector4() }, bz: { value: new THREE.Vector3(sc, gr, tare) } };
  m.polygonOffset = true; m.polygonOffsetFactor = -1; m.polygonOffsetUnits = -2;
  m.onBeforeCompile = p => { v(p); Object.assign(p.uniforms, U); p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute vec2 rb; varying vec2 vR;').replace('#include <begin_vertex>', '#include <begin_vertex>\n vR=rb;');
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nvarying vec2 vR; uniform vec3 bz;\n' + CAP).replace('#include <clipping_planes_fragment>', '#include <clipping_planes_fragment>' + TAIE.replace('dpl<-.004', 'dpl<-.05'))
      .replace('#include <opaque_fragment>', `#include <opaque_fragment>
 { vec2 b=vec2(vR.x*bz.x,vR.y*bz.y); float pz=.058,r=.03; float y=min(b.y,bz.y-b.y)-r; float s=b.x/pz; float x=(fract(s)-.5)*pz; float w=max(fwidth(b.y),1e-5); float d=length(vec2(x,y)); float far=smoothstep(.35,1.1,w/pz*2.); float cap=mix(1.-smoothstep(r-w,r+w*.5,d),1.-smoothstep(r-w,r+w,abs(y)),far);
   float vol=mix(.55+.6*sqrt(max(0.,1.-d*d/(r*r))),.95,far); float cz=.5+.5*cos(6.2832*(2.*s)+sin(b.y*60.+floor(s)*2.)*.9); cz=mix(cz,.5,far); float mij=smoothstep(0.,.02,abs(b.y-bz.y*.5)); vec3 h=diffuseColor.rgb*vol*1.12, q=vec3(.62,.53,.36)*(.25+.5*cz)*(.45+.55*mij);
   gl_FragColor.rgb=mix(gl_FragColor.rgb,mix(q,h,cap)*bz.z,1.); if(st>0.) gl_FragColor.rgb=mix(gl_FragColor.rgb,vec3(.085,.115,.215)*(.3+1.5*dot(gl_FragColor.rgb,vec3(.3,.55,.15))),st*.75); }`); };
  m.customProgramCacheKey = () => 'bis' + varf; return m;
}

/* ---------- proteinele mici ---------- */
let mini = null;
const aduce = () => mini ??= Promise.all([fetch('date/molecule/miniaturi.json' + VERS).then(r => r.json()), fetch('date/molecule/miniaturi.bin' + VERS).then(r => r.arrayBuffer())]).catch(e => { mini = null; throw e; });
/* geometria unei proteine; 1 unitate a scenei = 1/sc Å. Umbra dintre atomi și nuanța lanțului stau în culoarea vârfului, deci culoarea instanței dă nuanța mare */
export async function proteina(id, sc, invers = false) {
  const [I, b] = await aduce(); let q = 0; for (const k in I) { const { v, t } = I[k]; if (k === id) { const A = new Int16Array(b, q, v * 5), P = new Float32Array(v * 3), C = new Float32Array(v * 3), c = new THREE.Color(); for (let i = 0; i < v; i++) { for (let j = 0; j < 3; j++) P[i * 3 + j] = A[i * 5 + j] * .05 * sc * (invers && j < 2 ? -1 : 1); const u = 1 - .72 * Math.pow(A[i * 5 + 3] / 1000, 1.1), l = A[i * 5 + 4]; c.setRGB(u * (1 - .1 * (l % 2)), u * (1 - .09 * ((l >> 1) % 2)), u * (1 - .1 * ((l + 1) % 3 === 0))).toArray(C, i * 3); }
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setAttribute('color', new THREE.BufferAttribute(C, 3)); g.setIndex(new THREE.BufferAttribute(new Uint16Array(b.slice(q + v * 10, q + v * 10 + t * 6)), 1)); g.computeVertexNormals(); return g; } q += v * 10 + t * 6; q += (4 - q % 4) % 4; } throw new Error(id);
}
export const matProt = (c, o = {}) => mat(c, { varf: true, rim: .3, rough: .42, gran: .55, fr: 16, ...o });

/* proteine mărunte, presărate pe o membrană: `n` locuri alese din vârfurile ei */
export function pete(geo, n, bun, s = 5) {
  const P = geo.attributes.position.array, N = geo.attributes.normal.array, rnd = sansa(s), L = []; for (let k = 0; k < n * 40 && L.length < n; k++) { const i = Math.floor(rnd() * P.length / 3) * 3, p = V(P[i], P[i + 1], P[i + 2]), no = V(N[i], N[i + 1], N[i + 2]); if (bun(p, no) && L.every(q => q.p.distanceTo(p) > .24)) L.push({ p, n: no }); } return L;
}
/* fire subțiri și ondulate între două puncte */
export const fir2 = (a, b, r, rnd, am = .12, lat = 5) => { const P = []; for (let i = 0; i <= 6; i++) { const u = i / 6, k = Math.sin(u * 3.14) * am; P.push(a.clone().lerp(b, u).add(V((rnd() - .5) * 2 * k, (rnd() - .5) * 2 * k, (rnd() - .5) * 2 * k))); } return tub(new THREE.CatmullRomCurve3(P).getPoints(10), r, lat); };
export const bulgare = (r, s) => organic(sfera(1).scale(r, r * .8, r), r * .3, 3 / r, s);
/* mitocondria tăiată în lung: membrana externă, cea internă cu criste și matricea granulată, desenate o singură dată */
export function mitoSectiune(l, h) {
  const cv = document.createElement('canvas'), W = cv.width = 768, H = cv.height = Math.round(768 * h / l), x = cv.getContext('2d'), rnd = sansa(9), z = W / l, r = H / 2, cap = (m, f) => { x.beginPath(); x.roundRect(m, m, W - 2 * m, H - 2 * m, r - m); f(); };
  cap(1, () => { x.fillStyle = '#d98a5c'; x.fill(); }); cap(.09 * z, () => { x.fillStyle = '#3a1712'; x.fill(); }); cap(.16 * z, () => { x.fillStyle = '#e8a070'; x.fill(); }); cap(.24 * z, () => { x.fillStyle = '#7d3524'; x.fill(); x.save(); x.clip(); for (let i = 0; i < 2600; i++) { x.fillStyle = rnd() < .5 ? 'rgba(30,8,6,.35)' : 'rgba(255,170,120,.16)'; x.beginPath(); x.arc(rnd() * W, rnd() * H, 1 + rnd() * 2.6, 0, 7); x.fill(); } x.restore(); });
  const n = Math.round(l / .34); x.save(); x.beginPath(); x.roundRect(.17 * z, .17 * z, W - .34 * z, H - .34 * z, r); x.clip(); x.lineCap = x.lineJoin = 'round'; for (let i = 0; i < n; i++) { const X = (i + .75) / (n + .5) * W, sus = i % 2, lu = H * (.6 + rnd() * .2), f = rnd() * 6; const cale = () => { x.beginPath(); for (let k = 0; k <= 16; k++) { const u = k / 16, y = u * lu + .1 * z, a = X + Math.sin(u * 4 + f) * .07 * z + (u - .5) * .12 * z; x.lineTo(a, sus ? y : H - y); } x.stroke(); }; x.lineWidth = .185 * z; x.strokeStyle = '#e8a070'; cale(); x.lineWidth = .075 * z; x.strokeStyle = '#3a1712'; cale(); } x.restore();
  const t = new THREE.CanvasTexture(cv); t.colorSpace = THREE.SRGBColorSpace; t.anisotropy = 4; const s = new THREE.Shape(), R = h / 2, a = l / 2 - R; s.moveTo(-a, -R); s.lineTo(a, -R); s.absarc(a, 0, R, -1.5708, 1.5708); s.lineTo(-a, R); s.absarc(-a, 0, R, 1.5708, 4.7124); const g = new THREE.ShapeGeometry(s, 18), p = g.attributes.position, uv = g.attributes.uv; for (let i = 0; i < p.count; i++) uv.setXY(i, p.getX(i) / l + .5, p.getY(i) / h + .5); return { g, t };
}
