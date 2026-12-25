/* Microscopul: zoom continuu din modelul anatomic până la situl de legare al unui medicament.
   Fiecare nivel este o scenă 3D cu raza de circa 10 unități. Nivelul următor stă în punctul `tinta` al celui curent, micșorat de `raport` ori,
   iar u este adâncimea: -1 = modelul, 0 = primul nivel. Între două niveluri scara se schimbă exponențial, ca viteza de apropiere să pară constantă. */
import { THREE, V, MOBIL, lin, pas, taie, lumini, arunca } from './baza.js';
import { scenaReceptor, scenaSit, aduceMol } from './molecule.js';
import { scenaNeuron, scenaGlie, scenaAxon, PA, TPA } from './neuroni.js';
import { scenaSinapsa, scenaMembrana, scenaVas, scenaSenzor } from './sinapsa.js';
import { TESUT } from './tesut.js';
import { Anatomie } from './anatomie.js';
import { traseu, FARA_SIT } from './trasee.js';
import { traseuLoc, pagini, intrare } from './loc.js';
import * as voce from './voce.js';

const FAB = { neuron: scenaNeuron, glie: scenaGlie, axon: scenaAxon, sinapsa: scenaSinapsa, membrana: scenaMembrana, vas: scenaVas, senzor: scenaSenzor, receptor: scenaReceptor, sit: scenaSit };
const NUME = { tesut: 'Țesut', neuron: 'Celulă', glie: 'Glie', axon: 'Axon', sinapsa: 'Sinapsă', membrana: 'Membrană', vas: 'Capilar', senzor: 'Celulă', receptor: 'Moleculă', sit: 'Legare' };
const calm = matchMedia('(prefers-reduced-motion:reduce)');
const el = (t, p = {}, ...c) => { const n = document.createElement(t); for (const [k, v] of Object.entries(p)) k in n ? n[k] = v : n.setAttribute(k, v); n.append(...c.filter(x => x != null)); return n; };
const bt = (t, f, c = '') => el('button', { type: 'button', onclick: f, className: c, textContent: t });
const nr = (x, z = 1) => x.toFixed(z).replace('.', ',');
const VIT = { 1: '1×', .5: '½×', 1.5: '1,5×' };
let D = null, R = null, cam = null, rtA, rtB, rtO, comp = null, M = null, raf = 0;

function pagina() {
  if (D) return; const q = id => D.r.querySelector('#' + id); D = { r: el('div', { id: 'mic', hidden: true }) };
  D.r.innerHTML = `<div id="mic-fund"><canvas id="mic-cv" tabindex="0" aria-label="Scenă 3D animată. Trage pentru a roti, ciupește sau folosește rotița pentru a coborî sau a urca un nivel."></canvas></div><div id="mic-et" aria-hidden="true"></div>
<div id="mic-sus"><button type="button" id="mic-x" aria-label="Înapoi la atlas"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M15 5l-7 7 7 7"/></svg></button><div><h2 id="mic-tit"></h2><p id="mic-niv"></p></div><button type="button" id="mic-voce" aria-label="Voce" aria-pressed="false"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4 9.5v5h3.5L12 18.5v-13L7.5 9.5z"/><path class="und" d="M15.5 9a4 4 0 0 1 0 6M18 6.5a7.5 7.5 0 0 1 0 11"/><path class="nu" d="M16 9.5l5 5M21 9.5l-5 5"/></svg></button><button type="button" id="mic-text">Citește</button></div>
<div id="mic-cap"><div id="mic-lent" role="group" aria-label="Aceeași structură, privită de altă disciplină"></div><div id="mic-sub" role="group" aria-label="Subiectele disciplinei"></div></div>
<button type="button" id="mic-lama" hidden><img alt=""><span></span></button><aside id="mic-lame" class="mic-foaie" hidden></aside><aside id="mic-surse" class="mic-foaie" hidden></aside>
<nav id="mic-rail" aria-label="Nivelul de mărire"></nav><div id="mic-sc" aria-hidden="true"><i></i><span></span></div>
<div id="mic-regl" class="mic-foaie" hidden><figure id="mic-gr" hidden><canvas width="440" height="190"></canvas><figcaption></figcaption></figure><div id="mic-gls"></div></div>
<div id="mic-jos"><div id="mic-cmd"></div><p id="mic-faza" aria-live="polite"></p><div id="mic-timp"><button type="button" id="mic-joaca" aria-label="Pauză"></button><div id="mic-poz" role="slider" tabindex="0" aria-label="Pasul din animație" aria-valuemin="1"></div><button type="button" id="mic-vit" aria-label="Viteza animației">1×</button></div></div><div id="mic-inc" role="status" hidden>Se pregătește nivelul…</div>`;
  document.body.append(D.r); for (const k of ['fund', 'cv', 'et', 'niv', 'tit', 'text', 'voce', 'x', 'sc', 'gr', 'surse', 'faza', 'joaca', 'poz', 'vit', 'cmd', 'rail', 'inc', 'jos', 'timp', 'sus', 'cap', 'lent', 'sub', 'lama', 'lame', 'regl', 'gls']) D[k] = q('mic-' + k);
  D.x.onclick = () => inchide(); D.lama.onclick = () => foaie('lame'); D.text.onclick = () => { foaie(null); window.NeuroAtlasPerspective?.citeste(M.id); };
  D.joaca.onclick = () => joaca(!M.joaca); D.vit.onclick = () => { M.vit = M.vit === 1 ? 1.5 : M.vit === 1.5 ? .5 : 1; D.vit.textContent = VIT[M.vit]; };
  const arataVoce = () => D.voce.setAttribute('aria-pressed', String(voce.activa())); arataVoce(); D.voce.onclick = async () => { const er = await voce.comuta(); arataVoce(); if (!M) return; M.spus = null; M.mesaj = er && { t: er, p: performance.now() + 4000 }; if (voce.activa() && !M.joaca) joaca(true); };
  /* bara de pași: câte un segment pentru fiecare moment; se poate atinge sau trage */
  let trag = 0, x0 = 0; const laX = e => { const b = D.poz.getBoundingClientRect(), z = faze(), n = z.length, x = taie((e.clientX - b.left) / b.width, 0, .9999) * n, i = Math.floor(x); M.faza[nivel() + 1] = Math.min(.999, lin(z[i][0], z[i + 1]?.[0] ?? 1, trag === 2 ? x - i : .02)); };
  D.poz.addEventListener('pointerdown', e => { trag = 1; x0 = e.clientX; D.poz.setPointerCapture(e.pointerId); laX(e); }); D.poz.addEventListener('pointermove', e => { if (!trag || trag === 1 && Math.abs(e.clientX - x0) < 6) return; trag = 2; laX(e); }); for (const x of ['pointerup', 'pointercancel']) D.poz.addEventListener(x, () => { trag = 0; });
  D.poz.addEventListener('keydown', e => { const d = { ArrowRight: 1, ArrowUp: 1, ArrowLeft: -1, ArrowDown: -1 }[e.key]; if (!d) return; e.preventDefault(); e.stopPropagation(); const z = faze(), i = taie(pasActual(z) + d, 0, z.length - 1); M.faza[nivel() + 1] = z[i][0] + .002; });
  const P = new Map(); let d0 = 0, u0 = 0; const cv = D.cv;
  cv.addEventListener('pointerdown', e => { foaie(null); P.set(e.pointerId, [e.clientX, e.clientY]); try { cv.setPointerCapture(e.pointerId); } catch {} if (P.size === 2) { const [a, b] = [...P.values()]; d0 = Math.hypot(a[0] - b[0], a[1] - b[1]); u0 = M.u; } });
  cv.addEventListener('pointermove', e => { const a = P.get(e.pointerId); if (!a || !M) return; if (P.size === 1) { M.yT += (e.clientX - a[0]) * .0075; M.pT = taie(M.pT + (e.clientY - a[1]) * .006, -1.25, 1.35); } P.set(e.pointerId, [e.clientX, e.clientY]); if (P.size === 2) { const [p, q2] = [...P.values()], d = Math.hypot(p[0] - q2[0], p[1] - q2[1]); liber(u0 + Math.log2(d / d0) * .55); } });
  const gata = e => { P.delete(e.pointerId); if (P.size < 2 && M) M.atins = performance.now(); }; cv.addEventListener('pointerup', gata); cv.addEventListener('pointercancel', gata);
  cv.addEventListener('wheel', e => { e.preventDefault(); if (M) liber(M.uT - Math.sign(e.deltaY) * Math.min(.12, Math.abs(e.deltaY) * .0011)); }, { passive: false });
  addEventListener('keydown', e => { if (!M || /INPUT|SELECT/.test(e.target.tagName) && e.key !== 'Escape') return; if (e.key === 'Escape') { if (document.body.classList.contains('mic-text')) window.NeuroAtlasPerspective?.ascunde(); else if (['lame', 'surse', 'regl'].some(k => !D[k].hidden)) foaie(null); else inchide(); } else if (e.key === '+' || e.key === '=' || e.key === 'PageDown') mergi(nivel() + 1); else if (e.key === '-' || e.key === 'PageUp') mergi(nivel() - 1); else if (e.key === ' ' && e.target.tagName !== 'BUTTON') { e.preventDefault(); joaca(!M.joaca); } else if (e.key === 'ArrowLeft') M.yT -= .2; else if (e.key === 'ArrowRight') M.yT += .2; });
  addEventListener('resize', () => M && dim());
}
/* umbra de contact, la jumătate de rezoluție: dă volum și separă formele apropiate. Roșu pentru nivelul a, verde pentru b */
const NE = MOBIL ? 8 : 14, UMBRA = `varying vec2 q; uniform sampler2D da,db; uniform float wa,wb; uniform vec2 nf; uniform vec4 pr;
float z(sampler2D d,vec2 p){ float x=texture2D(d,p).r; return nf.x*nf.y/(nf.y-x*(nf.y-nf.x)); }
float umbra(sampler2D d){ float c=z(d,q); if(c>nf.y*.97) return 1.; vec2 g4=mod(floor(gl_FragCoord.xy),4.); float g=(g4.x*4.+mod(g4.x+g4.y*2.,4.)+.5)/16.*6.2832, s=0.; vec2 r=pr.xy/c;
 for(int i=0;i<${NE};i++){ float k=(float(i)+.5)/${NE}., t=float(i)*2.39996+g; float e=c-z(d,q+vec2(cos(t),sin(t))*r*k*k*1.25); s+=clamp(e/pr.z-.04,0.,1.)*(1.-smoothstep(1.,3.2,e/pr.z)); }
 return max(.12,1.-pr.w*s/${NE}.); }
void main(){ gl_FragColor=vec4(wa>0.?umbra(da):1.,wb>0.?umbra(db):1.,0.,1.); }`;
const COMPUNE = `varying vec2 q; uniform sampler2D a,b,o; uniform sampler2D da,db; uniform float wa,wb; uniform vec2 px,nf; uniform vec4 cd;
float z(sampler2D d,vec2 p){ float x=texture2D(d,p).r; return nf.x*nf.y/(nf.y-x*(nf.y-nf.x)); }
vec4 dep(vec4 c,sampler2D d,float f0,float f1){ float k=smoothstep(f0,f1,z(d,q)); c.rgb=mix(c.rgb,vec3(.035,.045,.095)*c.a,k*.86); return c; }
/* ce se află departe se și estompează, ca într-o fotografie cu un singur subiect clar */
vec4 clar(sampler2D t,sampler2D d,float f0,float f1){ vec4 c=texture2D(t,q); float z0=z(d,q),k=smoothstep(f0+(f1-f0)*.12,f1,z0); if(f1<=0.||k<.02) return c; vec4 s=c; float n=1.; for(int i=0;i<${MOBIL ? 8 : 14};i++){ float r=sqrt((float(i)+.7)/${MOBIL ? 8 : 14}.),g=float(i)*2.39996; vec2 p=q+vec2(cos(g),sin(g))*r*k*px*3.2; float w=smoothstep(f0,f0+(f1-f0)*.2,z(d,p)); s+=texture2D(t,p)*w; n+=w; } return s/n; }
void main(){ vec4 x=wa>0.?clar(a,da,cd.x,cd.y)*wa:vec4(0.),y=wb>0.?clar(b,db,cd.z,cd.w)*wb:vec4(0.); vec2 u=vec2(0.); for(int i=0;i<9;i++) u+=texture2D(o,q+px*1.35*vec2(float(i%3)-1.,float(i/3)-1.)).rg; u/=9.; x.rgb*=u.x; y.rgb*=u.y; if(wa>0.&&cd.y>0.) x=dep(x,da,cd.x,cd.y); if(wb>0.&&cd.w>0.) y=dep(y,db,cd.z,cd.w);
 gl_FragColor=y+x*(1.-y.a); float l=max(gl_FragColor.r,max(gl_FragColor.g,gl_FragColor.b)); gl_FragColor.rgb*=l>.7?(.7+.3*(1.-exp(-(l-.7)/.3)))/l:1.;
#include <colorspace_fragment>
}`;
/* pune pe ecran ce s-a desenat în rtA și rtB, cu ponderile wa și wb */
function compune(wa, wb, ca = 0, cb = 0) { const u = comp.m.uniforms, D0 = cam.far - 160; u.cd.value.set(D0 + ca, ca ? D0 + ca * 4 : 0, D0 + cb, cb ? D0 + cb * 4 : 0); const pf = .5 / Math.tan(cam.fov * Math.PI / 360), ra = 1.15; u.wa.value = wa; u.wb.value = wb; u.nf.value.set(cam.near, cam.far); u.pr.value.set(ra * pf / cam.aspect, ra * pf, ra, 1.55); u.px.value.set(1 / rtO.width, 1 / rtO.height); comp.q.material = comp.o; R.setRenderTarget(rtO); R.render(comp.s, comp.c); comp.q.material = comp.m; R.setRenderTarget(null); R.clear(); R.render(comp.s, comp.c); }
function pregateste() {
  if (R) return; R = new THREE.WebGLRenderer({ canvas: D.cv, antialias: true, alpha: true, powerPreference: 'high-performance' }); R.setClearColor(0, 0); cam = new THREE.PerspectiveCamera(32, 1, .05, 400);
  const o = { type: THREE.HalfFloatType, samples: MOBIL ? 2 : 4 }; rtA = new THREE.WebGLRenderTarget(4, 4, { ...o, depthTexture: new THREE.DepthTexture(4, 4) }); rtB = new THREE.WebGLRenderTarget(4, 4, { ...o, depthTexture: new THREE.DepthTexture(4, 4) });
  rtO = new THREE.WebGLRenderTarget(4, 4, { depthBuffer: false }); const uniforms = { a: { value: rtA.texture }, b: { value: rtB.texture }, o: { value: rtO.texture }, da: { value: rtA.depthTexture }, db: { value: rtB.depthTexture }, wa: { value: 1 }, wb: { value: 0 }, px: { value: new THREE.Vector2() }, nf: { value: new THREE.Vector2() }, pr: { value: new THREE.Vector4() }, cd: { value: new THREE.Vector4() } }, vertexShader = 'varying vec2 q; void main(){ q=uv; gl_Position=vec4(position.xy,0.,1.); }';
  comp = { s: new THREE.Scene(), c: new THREE.OrthographicCamera(-1, 1, 1, -1, 0, 1), o: new THREE.ShaderMaterial({ depthTest: false, depthWrite: false, uniforms, vertexShader, fragmentShader: UMBRA }), m: new THREE.ShaderMaterial({ depthTest: false, depthWrite: false, transparent: true, blending: THREE.CustomBlending, blendSrc: THREE.OneFactor, blendDst: THREE.OneMinusSrcAlphaFactor, uniforms, vertexShader, fragmentShader: COMPUNE }) }; comp.q = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), comp.m); comp.q.frustumCulled = false; comp.s.add(comp.q);
}
function dim() { M.dpr = M.dpr || Math.min(MOBIL ? 2 : devicePixelRatio || 1, 2); const w = Math.round(innerWidth * M.dpr), h = Math.round(innerHeight * M.dpr); /* redimensionarea golește imaginea, deci se face numai când chiar s-a schimbat ceva */ if (D.marime !== w + 'x' + h) { D.marime = w + 'x' + h; R.setPixelRatio(M.dpr); R.setSize(innerWidth, innerHeight, false); rtA.setSize(w, h); rtB.setSize(w, h); rtO.setSize(Math.ceil(w / 2), Math.ceil(h / 2)); } cam.aspect = innerWidth / innerHeight; M.jos = D.jos.offsetHeight + 12; D.r.style.setProperty("--jos-mic", M.jos + "px"); const cap = D.cap.offsetTop + D.cap.offsetHeight; M.cap = cap; const lib = innerHeight - cap - M.jos; const sus = cap + lib / 2 - innerHeight / 2; cam.setViewOffset(innerWidth, innerHeight, 0, -sus, innerWidth, innerHeight); cam.updateProjectionMatrix(); const f = Math.tan(cam.fov * Math.PI / 360) * 2; M.dist = Math.max(20.5 / (f * lib / innerHeight), 15.5 / (f * cam.aspect)); }

/* ultimul nivel posibil: unele molecule nu au un ligand legat în structură */
const ultim = () => M.L.length - 1 - (M.L[M.L.length - 1].d[0] === 'sit' && FARA_SIT.has(M.var?.receptor?.mol) ? 1 : 0);
/* foile mici: subiecte, surse, reglaje; una singură deschisă */
function foaie(k) { for (const x of ['lame', 'surse', 'regl']) D[x].hidden = x !== k || !D[x].hidden; if (k === 'regl') grafic(M.L[nivel()]?.s, true); }
/* pașii povestii de la nivelul curent */
const faze = () => { const n = nivel(), s = M.L[n]?.s, e = M.T.anat.etape; if (n < 0) return e ? e.map((x, i) => [i / e.length, x.nume]) : [[0, '']]; if (!s) return [[0, '']]; return M.S.med > .5 ? s.fazeMed || s.faze : s.fazeFara || s.faze; };
const pasActual = z => { const q = M.faza[nivel() + 1]; let i = 0; z.forEach((x, k) => { if (q >= x[0]) i = k; }); return i; };
const nivel = () => Math.round(M.uT);
const liber = u => { M.uT = taie(u, M.anat ? -1 : 0, ultim()); M.zbor = null; M.atins = performance.now(); };
function mergi(n, dur) { n = taie(n, M.anat ? -1 : 0, ultim()); M.zbor = { a: M.u, b: n, t: performance.now(), d: calm.matches ? 1 : dur || (1500 + 1300 * Math.abs(n - M.u)) }; M.uT = n; interfata(); }
function joaca(b) { const k = nivel() + 1; if (b && !M.joaca && M.faza[k] > .998) { M.faza[k] = 0; M.spus = null; } M.joaca = b; M.oprit = false; voce.pauza(!b); D.joaca.innerHTML = b ? '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M8 5v14M16 5v14"/></svg>' : '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M7 5l12 7-12 7z"/></svg>'; D.joaca.setAttribute('aria-label', b ? 'Pauză' : 'Pornește'); }

/* construiește un nivel la nevoie */
function aduNivel(i) {
  const L = M?.L[i]; if (!L || L.s || L.p) return L?.p; const m = M; L.p = (async () => { const [tip, par] = L.d, p = { ...par, ...(m.var?.[tip] || (tip === 'sit' && m.var?.receptor) || {}) }, s = tip === 'tesut' ? await TESUT[p.tip](p) : await FAB[tip](p); if (M !== m || !s) return null; const S = new THREE.Scene(); lumini(S); L.par = new THREE.Group(); L.par.add(s.grup); S.add(L.par); s.scena = S; s.par = p; const u = m.L[i + 1]?.d[0]; if (tip === 'tesut' && u !== 'neuron') s.raport = Math.min(.12, Math.max(.05, s.raport)); L.s = s; /* la primul nivel deschis, introducerea este ideea subiectului, spusă din perspectiva disciplinei */ if (m.rez == null && m.pag?.rezumat && i === Math.max(0, Math.round(m.uT))) m.rez = i; const intr = m.rez === i ? m.pag.rezumat : s.intro; L.int = intr ? Math.max(4, 1.6 + intr.split(' ').length * .34) : 0; if (Math.round(m.uT) === i) interfata(); return s; })().catch(e => { console.error('microscop', L.d[0], e); L.p = null; L.er = true; }); return L.p;
}
function elibereaza(i) { const L = M.L[i]; if (L?.s) { arunca(L.s.scena); L.s = null; } if (L) L.p = null; }

const fundal = { n: -9 };
/* opt: {structura: id-ul atins în model, din: ce era pe ecran când s-a schimbat subiectul, fir: pagina de la care a pornit seria de subiecte} */
export async function deschide(id, titlu, pag, opt = {}) {
  let T = traseu(id, pag); if (!T) return; pagina(); if (M) inchide(true); foaie(null); const N = window.NeuroAtlas;
  /* structura atinsă devine poarta de intrare, iar primul nivel este țesutul ei (loc.js) */
  const st = opt.structura && N?.dupaId(opt.structura); if (st) T = traseuLoc(id, st);
  M = { id, titlu, pag, T, opt, loc: st?.ro.replace(/ \(.*\)$/, ''), len: window.NeuroAtlasPerspective?.lentile(id, opt.structura, opt.fir) || [], L: T.niveluri.map(d => ({ d })), u: -1, uT: -1, y: .5, yT: .5, p: .16, pT: .16, faza: Array(T.niveluri.length + 1).fill(0), t: 0, vit: 1, joaca: true, S: { conc: .8, med: 1, boala: .75, faza0: 0 }, Sv: { conc: .8, med: T.med0 ?? 1, boala: T.anat.etape ? .02 : .75 }, var: T.variante?.[0]?.par, vi: 0, atins: -1e9, ultim: 0 };
  document.body.classList.add('mic-on'); D.r.hidden = false; D.fund.style.opacity = 0; D.vit.textContent = '1×'; pregateste(); joaca(!calm.matches); interfata(); dim();
  const m = M; const din = opt.din, laPoveste = din && din.tip == null && T.anat.etape, i0 = din && !laPoveste ? intrare(id, T.niveluri, din.niveluri, din.tip) : -1;
  if (i0 >= 0) { M.u = M.uT = M.ux = i0; M.asteapta = true; M.S.boala = M.Sv.boala = .75; M.y = M.yT = din.y; M.p = M.pT = din.p; M.vit = din.vit; D.vit.textContent = VIT[M.vit]; D.fund.style.opacity = 1; interfata(); }
  M.anat = N ? new Anatomie(T.anat, calm.matches) : null; if (!M.anat && i0 < 0) M.u = M.uT = 0; raf = requestAnimationFrame(cadru); aduNivel(Math.max(0, i0));
  if (M.anat) { D.inc.hidden = false; D.inc.textContent = i0 < 0 ? 'Se încarcă structurile din model…' : 'Se pregătește nivelul…'; await M.anat.porneste().catch(e => console.error(e)); if (M !== m) return; D.inc.hidden = true; }
  M.gata = true;
  if (i0 >= 0) { D.inc.hidden = false; await aduNivel(i0); if (M !== m) return; M.anat?.termina(); M.asteapta = false; interfata(); return; }
  interfata(); if (T.anat.etape && !T.anat.simultan) { M.crestere = performance.now(); return; }
  const tinta = T.start ?? 0; const plec = async () => { if (M !== m || m.uT !== -1) return; if (voce.vorbeste()) { m.auto = setTimeout(plec, 300); return; } await aduNivel(0); if (M === m && m.uT === -1) mergi(0, 3800); }; m.auto = setTimeout(plec, calm.matches ? 200 : Math.min(7000, citit(T.anat.text || '') * 900));
}
export function inchide(schimb) { if (!M) return; cancelAnimationFrame(raf); clearTimeout(M.auto); M.L.forEach((_, i) => elibereaza(i)); M.anat?.gata(); voce.taci(); M = null; D.r.hidden = true; D.et.replaceChildren(); document.body.classList.remove('mic-on'); window.dispatchEvent(new Event('resize')); if (schimb !== true) window.dispatchEvent(new Event('mic-inchis')); }

/* ---------- interfața ---------- */
const glis = (nume, cheie, scrie) => { const o = el('output', {}), i = el('input', { type: 'range', min: 0, max: 100, value: Math.round(M.Sv[cheie] * 100), 'aria-label': nume }), s = () => { o.textContent = scrie(i.value / 100); }; i.oninput = () => { M.Sv[cheie] = i.value / 100; M.crestere = 0; s(); }; i.scrie = s; s(); return el('label', { className: 'mic-gl' }, el('span', {}, nume, o), i); };
const fractie = (a, b) => v => v < .04 ? a : v > .96 ? b : Math.round(v * 100) + ' %';
function interfata() {
  if (!M) return; const n = nivel(), an = n < 0, L = M.L[n], s = L?.s, T = M.T, p = s?.par || L?.d[1] || {}, tip = L?.d[0], act = M.len.find(x => x.d === M.id.split('/')[0]);
  /* titlul este structura atinsă și nu se schimbă de la o disciplină la alta; dedesubt stă ce se vede acum */ const cine = M.loc || M.titlu, ce = an ? (T.anat.titlu || 'Modelul anatomic') : s?.titlu || NUME[tip]; D.tit.textContent = cine.replace(/-/g, '\u2011'); /* un titlu pe două rânduri coboară rândul disciplinelor */ D.r.style.setProperty('--tit2', Math.max(0, D.tit.offsetHeight - 24) + 'px'); D.niv.textContent = ce.replace(/(ul|le|a)$/, '') === cine.replace(/(ul|le|a)$/, '') ? NUME[tip] : ce; if (M.ux !== n && M.oprit) joaca(true); /* naratorul a încheiat nivelul de dinainte */ M.ux = n; D.r.dataset.niv = an ? 'anat' : 'mic';
  const du = pg => window.NeuroAtlasPerspective.intra(pg.id, { structura: M.opt.structura, fir: M.opt.fir || M.id, din: { tip: nivel() < 0 ? null : M.L[nivel()].d[0], niveluri: nivel() < 0 ? [] : M.L.map(l => l.d), y: M.y, p: M.p, vit: M.vit } });
  if (M.capPt !== M.id) {
    M.capPt = M.id; D.lent.replaceChildren(...M.len.map(x => { const b = bt(x.nume, () => x !== act && du(x.pagini[0])); b.style.setProperty('--cul', x.cul); b.setAttribute('aria-pressed', String(x === act)); if (!x.pagini.length) { b.disabled = true; b.title = 'Fără un subiect pentru acest loc'; } return b; }));
    D.sub.style.setProperty('--cul', act?.cul || 'var(--acc)'); D.sub.replaceChildren(...(act?.pagini || []).map(pg => { const b = bt(pg.titlu, () => pg.id !== M.id && du(pg)); b.setAttribute('aria-pressed', String(pg.id === M.id)); return b; }), bt('Toate subiectele', () => { inchide(true); window.NeuroAtlasPerspective?.comuta(true); }, 'mic-toate')); D.sub.scrollLeft = Math.max(0, (D.sub.querySelector('[aria-pressed=true]')?.offsetLeft || 0) - 40);
    D.fig = window.NeuroAtlasPerspective?.lame(M.id) || []; D.lame.replaceChildren(el('button', { type: 'button', className: 'mic-inch', 'aria-label': 'Închide', textContent: '×', onclick: () => foaie(null) }), el('h3', { textContent: D.fig.length > 1 ? 'Preparate reale' : 'Preparat real' }), ...D.fig); if (D.fig.length) { D.lama.firstElementChild.src = D.fig[0].querySelector('img').getAttribute('src'); D.lama.lastElementChild.textContent = D.fig.length > 1 ? `${D.fig.length} preparate reale` : 'Preparat real'; }
  }
  D.lama.hidden = an || !D.fig.length || ['sinapsa', 'membrana', 'receptor', 'sit'].includes(tip) && !/sinapsa-em|placa|miastenia/.test(M.id);
  D.cap.style.top = innerWidth < 1180 && innerHeight > 480 ? D.sus.offsetTop + D.sus.offsetHeight + 'px' : '';
  D.rail.replaceChildren(...['Anatomie', ...M.L.slice(0, ultim() + 1).map(l => NUME[l.d[0]])].flatMap((t, i) => { if (!i && !M.anat && window.NeuroAtlas === undefined) return []; const b = bt('', () => mergi(i - 1)); b.append(el('span', { textContent: t }), el('i')); b.setAttribute('aria-label', t); b.setAttribute('aria-current', String(i - 1 === n)); return [b]; }));
  /* comenzile care contează pentru poveste stau la vedere; restul, în Reglaje */
  const c = [], r = [], med = !an && tip !== 'sit' && p.med, bol = an ? T.anat.etape && !T.anat.simultan : p.boala;
  if (T.variante?.length > 1 && ['receptor', 'sit', 'sinapsa', 'membrana'].includes(tip)) { const x = el('select', { className: 'mic-sel', 'aria-label': 'Alege substanța sau receptorul' }, ...T.variante.map((v, i) => el('option', { value: i, textContent: v.nume }))); x.value = M.vi; x.onchange = () => { M.vi = +x.value; M.var = T.variante[M.vi].par; if (nivel() > ultim()) mergi(ultim(), 700); const k = nivel(); M.L.forEach((l, i) => { if (['receptor', 'sit', 'sinapsa', 'membrana'].includes(l.d[0])) elibereaza(i); }); M.faza[k + 1] = 0; aduNivel(k); interfata(); }; c.push(x); }
  if (med) { const b = el('button', { type: 'button', className: 'mic-com', role: 'switch', onclick: () => { M.Sv.med = M.Sv.med > .5 ? 0 : 1; b.setAttribute('aria-checked', String(M.Sv.med > .5)); } }, el('i'), med.nume); b.setAttribute('aria-checked', String(M.Sv.med > .5)); c.push(b); }
  if (bol) { const e = T.anat.etape, st = an ? v => { const k = Math.min(e.length - 1, Math.floor(v * e.length)); return e[k].st || `${k + 1} din ${e.length}`; } : fractie('normal', 'sever'); c.push(glis(an ? T.anat.scala || 'Evoluția bolii' : 'Severitatea bolii', 'boala', st)); }
  if (tip === 'sinapsa') r.push(glis('Transmițător eliberat', 'conc', fractie('deloc', 'maxim'))); else if (tip === 'receptor' && s?.mol && s.mol.tip === 'canal' && !p.voltaj && s.mol.liganzi.length) r.push(glis('Agonist legat', 'conc', fractie('deloc', 'maxim')));
  const x = [], gr = s && (s.curbaV || s.trasa || s.curbaR);
  if (s?.vecini && !s._mic?.visible) x.push(bt(s.vecini() ? 'Ascunde țesutul din jur' : 'Arată țesutul din jur', () => { foaie(null); s.vecini(!s.vecini()); interfata(); }, 'mic-com'));
  if (s?.micro) { const b = bt('Micrografie reală', async () => { const on = !(s._mic?.visible); foaie(null); if (on) s.vecini?.(false); const m = await s.micro(on); interfata(); if (on && m) { const n = V(0, 0, 1).applyQuaternion(m.quaternion); if (n.dot(cam.position) < 0) n.negate(); M.yT = Math.atan2(n.x, n.z); while (M.yT - M.y > Math.PI) M.yT -= 2 * Math.PI; while (M.yT - M.y < -Math.PI) M.yT += 2 * Math.PI; M.pT = Math.asin(taie(n.y, -.95, .95)); } }, 'mic-com'); b.setAttribute('aria-pressed', String(!!s._mic?.visible)); x.push(b); }
  if (M.pag?.simulare) x.push(bt('Calculează', () => { foaie(null); window.NeuroAtlasPerspective?.citeste(M.id, true); }, 'mic-com')); x.push(bt('Surse', () => foaie('surse'), 'mic-com'));
  /* pe ecran rămân doar comenzile poveștii; graficul, reglajele, imaginile și sursele stau într-o singură foaie */
  c.push(bt('Mai multe', () => foaie('regl'), 'mic-com')); r.push(el('div', { className: 'mic-alte' }, ...x));
  D.gls.replaceChildren(...r); D.cmd.replaceChildren(...c); M.pz = null;
  const sr = an ? (T.anat.surse || []) : s?.surse || [], mol = s?.mol; D.surse.replaceChildren(el('h3', { textContent: 'Ce simplifică' }), el('p', { textContent: an ? (T.anat.nota || 'Structurile sunt cele din modelul anatomic. Punctele luminoase arată direcția semnalului, nu viteza lui reală.') : [s?.nota, p.extra].filter(Boolean).join(' ') || 'Schemă.' }), el('h3', { textContent: 'Surse' }), el('ul', {}, ...[...(mol ? [[`Protein Data Bank ${mol.pdb}`, `https://www.rcsb.org/structure/${mol.pdb}`], ...(mol.inactiv ? [[`Protein Data Bank ${mol.inactiv.pdb}, forma inactivă`, `https://www.rcsb.org/structure/${mol.inactiv.pdb}`]] : []), ['Orientarea în membrană: baza OPM', 'https://opm.phar.umich.edu/']] : []), ...sr].map(([t, u]) => el('li', {}, u ? el('a', { href: u, target: '_blank', rel: 'noopener', textContent: t }) : t))), sr.length || mol ? '' : el('p', { textContent: 'Afirmațiile din pagina subiectului au sursele lor. Această scenă este o schemă, fără măsurători proprii.' }));
  grafic(s, true); D.timp.style.display = an && !T.anat.simultan ? 'none' : ''; if (D.jos.offsetHeight + 12 !== M.jos || D.cap.offsetTop + D.cap.offsetHeight !== M.cap) dim();
}
/* graficul mic: potențialul de membrană sau fracția de receptori deschiși, cu cursorul pe momentul din scenă */
function grafic(s, nou) {
  const c = s && (s.curbaV ? { x: s.curbaV.t.filter(t => t <= TPA), y: s.curbaV.v, nume: 'Potențialul de membrană, mV', y0: -95, y1: 45, f: v => v - 65, cul: '#c98500', un: 'ms' } : s.trasa ? { x: PA().s.t, y: PA().s.v, nume: 'Potențialul la corpul celular, mV', y0: -95, y1: 45, f: v => v - 65, cul: '#c98500', un: 'ms' } : s.curbaR ? { x: s.curbaR.t, y: s.curbaR.y, nume: s.curbaR.nume + ', fracție', y0: 0, y1: Math.ceil(s.curbaR.max * 5) / 5, f: v => v, cul: '#1fa3b5', un: 'ms' } : null);
  if (nou) { D.gr.hidden = !c; if (c) D.gr.lastElementChild.textContent = c.nume; } if (!c || D.regl.hidden) return; const cv = D.gr.firstElementChild, g = cv.getContext('2d'), W = 440, H = 190, X0 = 62, Y1 = 162, w = W - X0 - 12, h = Y1 - 14, xm = c.x[c.x.length - 1], px = x => X0 + x / xm * w, py = y => Y1 - (y - c.y0) / (c.y1 - c.y0) * h; g.clearRect(0, 0, W, H); g.font = '20px "JetBrains Mono",monospace'; g.fillStyle = '#93a0b8'; g.strokeStyle = '#1d2740'; g.lineWidth = 2; g.textAlign = 'right'; for (const y of c.y0 < 0 ? [-65, 0, 40] : [0, c.y1 / 2, c.y1]) { g.beginPath(); g.moveTo(X0, py(y)); g.lineTo(W - 12, py(y)); g.stroke(); g.fillText(nr(y, c.y0 < 0 ? 0 : 1).replace('-', '−'), X0 - 8, py(y) + 6); } g.textAlign = 'left'; g.fillText('0', X0, H - 6); g.textAlign = 'right'; g.fillText(Math.round(xm) + ' ' + c.un, W - 12, H - 6);
  g.strokeStyle = c.cul; g.lineWidth = 4; g.lineJoin = 'round'; g.beginPath(); const st = Math.max(1, Math.floor(c.x.length / 300)); for (let i = 0; i < c.x.length; i += st) i ? g.lineTo(px(c.x[i]), py(c.f(c.y[i]))) : g.moveTo(px(0), py(c.f(c.y[0]))); g.stroke(); const f = M.faza[nivel() + 1], ms = s.ms ? s.ms(f) : f < .4 ? 0 : (f - .4) / .5 * xm; if (ms >= 0 && ms <= xm) { const i = Math.min(c.x.length - 1, Math.floor(ms / xm * (c.x.length - 1))); g.fillStyle = '#fff'; g.beginPath(); g.arc(px(ms), py(c.f(c.y[i])), 7, 0, 7); g.fill(); }
}

/* ---------- etichete ---------- */
const pv = V(); let el0 = [];
function etichete(L, mat, op, an) {
  const S = an ? { etichete: x => M.anat.etichete(x) } : L?.s, cam2 = an ? M.anat._.cam : cam, nmax = an ? innerWidth < 700 ? 5 : 9 : S?.focus ? S.nmax || 8 : innerWidth < 700 ? 3 : 5, W = innerWidth, H = innerHeight; const C = []; if (S && op > .05) for (const e of S.etichete(M.S)) { if (!an && S.focus && L.rl && (e.fara ? L.rl.has(e.fara) : e.rol ? !e.rol.split(' ').some(x => L.rl.has(x)) : !e.pasi)) continue; if (!an && S.focus && !L.rl && e.fara) continue; if (e.pasi && !e.pasi.some(x => M.S.f >= x[0] && M.S.f < x[1])) continue; const q = typeof e.p === 'function' ? e.p(M.S) : e.p; if (!q) continue; pv.copy(q).applyMatrix4(mat).project(cam2); if (pv.z > 1 || Math.abs(pv.x) > .98) continue; const y = (.5 - pv.y / 2) * H; if (y < M.cap || y > H - M.jos - 8) continue; C.push({ e, x: (pv.x / 2 + .5) * W, y, z: pv.z }); }
  C.sort((a, b) => (b.e.imp || 0) - (a.e.imp || 0)); const rl = D.rail.querySelector('[aria-current=true]')?.getBoundingClientRect(), pus = rl ? [[rl.left, rl.top + rl.height / 2 - 13, rl.width, 26]] : [], ok = []; for (const c of C) { if (ok.length >= nmax) break; const w = Math.min(W * .5, c.e.text.length * 7.2 + 22), h = 22; let best = null; for (const [dx, dy] of [[14, -h / 2], [-w - 14, -h / 2], [10, -h - 12], [10, 12], [-w - 10, -h - 12], [-w - 10, 12], [14, -h * 2.2], [14, h * 1.4]]) { const x = taie(c.x + dx, 6, W - w - (innerWidth < 700 ? 34 : 110)), y = c.y + dy; if (y < M.cap || y + h > H - M.jos - 4) continue; if (pus.every(p => x + w < p[0] - 3 || x > p[0] + p[2] + 3 || y + h < p[1] - 3 || y > p[1] + p[3] + 3)) { best = [x, y, w, h]; break; } } if (!best) continue; pus.push(best); ok.push([c, best]); }
  while (el0.length < ok.length) { const d = el('div', { className: 'mic-e' }), s = document.createElementNS('http://www.w3.org/2000/svg', 'svg'), l = document.createElementNS('http://www.w3.org/2000/svg', 'line'); s.append(l); const b = el('span'); D.et.append(s, d); d.append(b); el0.push({ d, s, l, b }); if (!d.parentNode) D.et.append(d); }
  el0.forEach((x, i) => { const o = ok[i]; if (!o) { x.d.style.display = x.s.style.display = 'none'; return; } const [c, [bx, by, bw, bh]] = o; if (!x.d.isConnected) D.et.append(x.s, x.d); x.d.style.display = x.s.style.display = ''; x.d.style.transform = `translate(${bx.toFixed(1)}px,${by.toFixed(1)}px)`; x.d.style.opacity = x.s.style.opacity = op; if (x.t !== c.e.text) { x.t = c.e.text; x.b.textContent = c.e.text; } x.d.className = 'mic-e ' + (c.e.cls || ''); const rw = bw; const ex = bx > c.x ? bx + 2 : bx + rw < c.x ? bx + rw - 2 : taie(c.x, bx + 6, bx + 40), ey = by > c.y ? by : by + bh < c.y ? by + bh : by + bh / 2; x.l.setAttribute('x1', c.x); x.l.setAttribute('y1', c.y); x.l.setAttribute('x2', ex); x.l.setAttribute('y2', ey); });
}

/* ---------- cadrul ---------- */
const m4 = new THREE.Matrix4(), foc = V(), zero = V();
function cadru(acum) {
  raf = requestAnimationFrame(cadru); if (!M || M.asteapta || document.hidden) return; const dt = Math.min(.1, (acum - (M.ultim || acum)) / 1000); masoara(acum - M.ultim); M.ultim = acum; const S = M.S; M.t += M.joaca ? dt * M.vit * .65 : 0;
  /* stadiile bolii: fiecare rămâne pe ecran cât este citit sau rostit */
  /* cine coboară înainte de ultimul stadiu vede tot boala, nu țesutul sănătos sub textul bolii */
  if (M.crestere && nivel() >= 0) { M.crestere = 0; M.Sv.boala = Math.max(M.Sv.boala, .75); const i = D.cmd.querySelector('input'); if (i) { i.value = M.Sv.boala * 100; i.scrie(); } }
  if (M.crestere && acum - M.crestere > 900 && nivel() < 0) { const E = M.T.anat.etape, k = Math.min(E.length - 1, Math.floor(M.Sv.boala * E.length)), x = M.Sv.boala + dt * M.vit / E.length / citit(E[k].nume); M.Sv.boala = taie(voce.vorbeste() ? Math.min(x, (k + 1) / E.length - 1e-3) : x, .02, 1); const i = D.cmd.querySelector('input'); if (i) { i.value = M.Sv.boala * 100; i.scrie(); } if (M.Sv.boala >= 1) M.crestere = 0; }
  for (const k of ['conc', 'med', 'boala']) S[k] += (M.Sv[k] - S[k]) * Math.min(1, dt * 6);
  /* zborul între niveluri; așteaptă să fie gata scena următoare */
  if (M.zbor) { const z = M.zbor, sus = Math.floor(Math.max(M.u, -1) + (z.b > z.a ? 1.0001 : -.0001)), nec = taie(z.b > z.a ? sus : Math.floor(M.u + .0001), 0, ultim()); aduNivel(nec); if (!M.L[nec].s && !M.L[nec].er && z.b !== -1) { z.t += acum - (z.vaz || acum); z.vaz = acum; D.inc.hidden = false; D.inc.textContent = 'Se pregătește nivelul…'; } else { z.vaz = acum; if (!D.inc.hidden) D.inc.hidden = true; const k = taie((acum - z.t) / z.d), n = Math.max(1, Math.abs(z.b - z.a)); M.u = lin(z.a, z.b, n > 1.5 ? (pas(0, 1, k) + k) / 2 : pas(0, 1, k)); if (k >= 1) { M.u = z.b; M.zbor = null; } } }
  else { if (M.gata && !D.inc.hidden) D.inc.hidden = true; const inact = acum - M.atins > 700; if (inact && Math.abs(M.uT - Math.round(M.uT)) > .001) { const f = M.uT - Math.floor(M.uT); /* te poți apropia puțin de scenă; mai departe se trece la nivelul cel mai apropiat, fără oprire între două niveluri */ if (f > .17 || M.uT < 0) M.uT += (Math.round(M.uT) - M.uT) * Math.min(1, dt * 4); } M.u += (M.uT - M.u) * Math.min(1, dt * 9); if (Math.abs(M.uT - M.u) < .0008) M.u = M.uT; }
  if (nivel() !== M.ux) interfata(); const u = M.u, i = Math.max(-1, Math.floor(u + 1e-6)), f = u - i;
  /* modelul anatomic */
  if (M.anat) { if (u > -.999 && !M.plecat) { M.plecat = true; M.anat.pleaca(); } if (M.plecat && u < 0) M.anat.apropie(taie(u + 1)); if (u <= -.999 && M.plecat) { M.plecat = false; M.anat.apropie(0); } if (u < -.4) { S.faza0 = M.faza[0]; M.anat.pas(M.t, S, u <= -.999); } }
  D.fund.style.opacity = i < 0 ? pas(.45, .95, f) : 1; D.r.dataset.trece = u < -.5 ? '1' : '';
  const n = nivel(), a = i < 0 ? null : M.L[i], b = f > 1e-4 || i < 0 ? M.L[i + 1] : null; if (i >= 0) aduNivel(i); if (b) aduNivel(i + 1); if (M.joaca && !M.zbor && i >= 0 && f < .02 && M.L[i].s && M.faza[i + 1] > .15) i + 1 <= ultim() && aduNivel(i + 1); M.L.forEach((_, k) => { if (Math.abs(k - u) > 2.6) elibereaza(k); });
  M.y += (M.yT - M.y) * Math.min(1, dt * 10); M.p += (M.pT - M.p) * Math.min(1, dt * 10); if (M.joaca && !calm.matches) M.yT += Math.sin(acum * .00022) * .0006; /* scenele cu mai mulți pași spun unde trebuie privit; între niveluri camera revine în centru */
  const sv = i < 0 ? null : M.L[f > .5 ? i + 1 : i]?.s, vd = !M.zbor && !inIntro(f > .5 ? i + 1 : i) && sv?.vedere?.(M.faza[(f > .5 ? i + 1 : i) + 1]), ef = calm.matches ? 1 : Math.min(1, dt * 1.4), wf = i < 0 ? 0 : f < .5 ? 1 - pas(0, .3, f) : pas(.7, 1, f); M.fo ??= V(); M.fk ??= 1; M.fo.lerp(vd ? vd[1] : zero, ef); M.fk += ((vd ? vd[2] : 1) - M.fk) * ef;
  const ds = M.dist / lin(1, M.fk, wf), fo = foc.copy(M.fo).multiplyScalar(wf); cam.position.set(fo.x + Math.sin(M.y) * Math.cos(M.p) * ds, fo.y + Math.sin(M.p) * ds, fo.z + Math.cos(M.y) * Math.cos(M.p) * ds); cam.lookAt(fo); cam.near = .08; cam.far = ds + 160; cam.updateProjectionMatrix(); cam.updateMatrixWorld();
  const ani = (L, k, activ) => { if (!L?.s) return; if (M.joaca && activ && !M.zbor && k === nivel()) inainte(k, dt, L.s.durata); L.s.pas(M.faza[k + 1], M.t, S); lumineaza(L, k, dt); };
  if (n < 0) { if (M.joaca && M.T.anat.simultan) inainte(-1, dt, 12); }
  let fa = 0, e = 0; if (a?.s) { const r = a.s.raport, z = a.s.tinta || V(); fa = 1; const k = Math.pow(r, -f), w = pas(0, 1, f); a.par.scale.setScalar(k); a.par.position.copy(z).multiplyScalar((1 - w)).addScaledVector(z, -k); ani(a, i, f < .5); a.s.taie?.(-a.par.position.clone().applyMatrix4(cam.matrixWorldInverse).z - 1.2 * k, cam); fa = 1 - pas(.45, .85, f); a.par.updateMatrixWorld(true); }
  if (b?.s) { const r = i < 0 ? .06 : a?.s?.raport || .06, z = i < 0 ? V() : a?.s?.tinta || V(), k = Math.pow(r, 1 - f), w = pas(0, 1, f); b.par.scale.setScalar(k); b.par.position.copy(z).multiplyScalar(i < 0 ? 0 : 1 - w); ani(b, i + 1, f >= .5); const c = b.par.position.clone().applyMatrix4(cam.matrixWorldInverse); b.s.taie?.(-c.z - 1.2 * k, cam); e = i < 0 ? pas(.4, .8, f) : pas(.18, .5, f); b.par.updateMatrixWorld(true); }
  if (a?.s && b?.s && f > .002) { R.setRenderTarget(rtA); R.clear(); if (fa > 0) R.render(a.s.scena, cam); R.setRenderTarget(rtB); R.clear(); if (e > 0) R.render(b.s.scena, cam); compune(fa, e, (a.s.ceata || 0) * a.par.scale.x, (b.s.ceata || 0) * b.par.scale.x); } else { const x = f > .5 || i < 0 ? b : a; R.setRenderTarget(null); R.clear(); if (x?.s) { R.setRenderTarget(rtA); R.clear(); R.render(x.s.scena, cam); compune(i < 0 ? e : 1, 0, x.s.ceata || 0); } }
  S.f = n >= 0 ? M.faza[n + 1] : 0; const act = f > .5 ? b : a, oe = f > .5 ? pas(.82, 1, f) : 1 - pas(.17, .3, f); if (n < 0 && u < -.9 && M.anat && !M.anat.zb && M.anat.lista) etichete(null, m4.identity(), 1, true); else etichete(act, act?.s ? act.par.matrixWorld : m4, act ? oe : 0);
  const s = act?.s; if (n >= 0 && s && act === M.L[n]) { pasi(); const pe = innerHeight / (Math.tan(cam.fov * Math.PI / 360) * 2 * ds), un = s.scara / 10, [v, l] = scara(un, pe, s.unit); D.sc.firstElementChild.style.width = l + 'px'; D.sc.lastElementChild.textContent = v; grafic(s); }
  else if (n < 0) { const et = M.T.anat.etape; if (et && !M.T.anat.simultan) text(et[Math.min(et.length - 1, Math.floor(M.Sv.boala * et.length))].nume); else if (et) pasi(); else text(M.T.anat.text || ''); }
}
/* lumina urmează povestea: rolurile pasului curent rămân colorate, restul se stinge. Cât ține introducerea, totul este luminat; la coborâre, doar locul în care se intră */
const inIntro = k => { const L = M.L[k]; return L?.s && L.int > 0 && M.faza[k + 1] < 1e-4; };
function lumineaza(L, k, dt) {
  const s = L.s; if (!s.focus) return; const jos = M.zbor && M.zbor.b > k && s.erou !== null, r = jos ? s.erou || 'erou' : inIntro(k) ? null : s.focus(M.faza[k + 1], M.S); L.rl = r ? new Set(r.split(' ')) : null; const e = calm.matches ? 1 : Math.min(1, dt * 3.2);
  const du = (o, r) => { r = o.userData.rol || r; const m = o.material; if (m && !Array.isArray(m)) { const u = m.userData.u?.st, v = !L.rl || r === '*' || r && r.split(' ').some(x => L.rl.has(x)) ? 0 : o.userData.stins ?? .86, q = (m.userData.st ?? 0) + (v - (m.userData.st ?? 0)) * e; m.userData.st = q; if (u) u.value = q; else if (o.isPoints || o.isLine) { m.userData.op ??= m.opacity; m.opacity = m.userData.op * (1 - q); } } for (const c of o.children) du(c, r); }; du(s.grup, null);
}
/* bara de pași: segmentele deja trecute sunt pline, cel curent se umple */
function pasi() { const z = faze(), i = pasActual(z), q = M.faza[nivel() + 1]; if (M.pz !== z.length) { M.pz = z.length; D.poz.replaceChildren(...z.map(() => el('i'))); D.poz.setAttribute('aria-valuemax', z.length); } [...D.poz.children].forEach((x, k) => { const v = k < i ? 1 : k > i ? 0 : taie((q - z[i][0]) / ((z[i + 1]?.[0] ?? 1) - z[i][0])); x.style.setProperty('--p', v.toFixed(3)); }); D.poz.setAttribute('aria-valuenow', i + 1); D.poz.setAttribute('aria-valuetext', z[i][1]); const it = nivel() >= 0 && inIntro(nivel()); D.faza.classList.toggle('intro', !!it); if (it) text(M.rez === nivel() ? M.pag.rezumat : M.L[nivel()].s.intro, true); else text(z[i][1]); }
/* timpul de citire al unui pas, în secunde; cu vocea pornită, cel puțin cât rostirea */
const citit = t => Math.max(4.5, 2.4 + t.split(/\s+/).length * .5, voce.activa() ? voce.durata(t) + .8 : 0);
/* povestea înaintează pas cu pas; nu trece mai departe cât vorbește naratorul, iar cu vocea pornită se oprește la sfârșit */
function inainte(n, dt, durata) {
  if (n >= 0 && inIntro(n)) { M.L[n].int -= dt * M.vit; return; }
  const z = faze(), i = pasActual(z), a = z[i][0], b = z[i + 1]?.[0] ?? 1, q = M.faza[n + 1] + dt * M.vit * (b - a) / Math.max(citit(z[i][1]), durata * (b - a));
  if (q < b - 1e-4) M.faza[n + 1] = q; else if (voce.vorbeste()) M.faza[n + 1] = Math.max(M.faza[n + 1], b - 2e-4); else if (b < 1) M.faza[n + 1] = b; else if (voce.activa()) { M.faza[n + 1] = .9995; joaca(false); M.oprit = true; } else M.faza[n + 1] = 0;
}
/* pornește rostirea când pasul de pe ecran s-a schimbat și scena stă pe loc */
function rosteste(t) { if (!voce.activa() || !M.joaca && !M.crestere || M.zbor || Math.abs(M.u - nivel()) > .02) { if (M.zbor && M.spus) { voce.taci(); M.spus = null; } return; } const k = nivel() + '|' + t; if (k !== M.spus) { M.spus = k; voce.spune(t, M.vit); } }
let ultT = ''; function text(t, mut) { if (!mut) rosteste(t); if (M.mesaj) { if (performance.now() < M.mesaj.p) t = M.mesaj.t; else M.mesaj = null; } if (t !== ultT) { ultT = t; D.faza.textContent = t; if (M && D.jos.offsetHeight + 12 !== M.jos) dim(); } }
/* bara de scară: un este câte unități de lungime are o unitate de scenă */
function scara(un, pe, unit) { const mic = { 'Å': ['Å', 1, [['nm', 10]]], nm: ['nm', 1, [['µm', 1000]]], 'µm': ['µm', 1, [['mm', 1000], ['nm', .001]]] }[unit]; const t = 90 / pe * un; let p = 10 ** Math.floor(Math.log10(t)), v = p; for (const k of [1, 2, 5]) if (k * p <= t) v = k * p; let x = v, n = mic[0]; for (const [m, q] of mic[2]) if (q > 1 ? v >= q : v < 1) { x = v / q; n = m; } return [String(+x.toPrecision(3)).replace('.', ',') + ' ' + n, v / un * pe]; }
/* telefonul care nu ține pasul primește o rezoluție mai mică */
function masoara(ms) { if (ms > 400) return; M.lent = Math.max(0, (M.lent || 0) + (ms > 34 ? 1 : -.4)); if (M.lent > 28 && M.dpr > 1) { M.dpr = Math.max(1, M.dpr * .78); M.lent = 0; dim(); } }

window.Microscop = { deschide, inchide, mergi: n => M && mergi(n), stare: () => M, are: traseu, pagini, traseuLoc };
