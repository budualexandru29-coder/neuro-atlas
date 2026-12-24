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

const FAB = { neuron: scenaNeuron, glie: scenaGlie, axon: scenaAxon, sinapsa: scenaSinapsa, membrana: scenaMembrana, vas: scenaVas, senzor: scenaSenzor, receptor: scenaReceptor, sit: scenaSit };
const NUME = { tesut: 'Țesut', neuron: 'Celulă', glie: 'Glie', axon: 'Axon', sinapsa: 'Sinapsă', membrana: 'Membrană', vas: 'Capilar', senzor: 'Celulă', receptor: 'Moleculă', sit: 'Legare' };
const calm = matchMedia('(prefers-reduced-motion:reduce)');
const el = (t, p = {}, ...c) => { const n = document.createElement(t); for (const [k, v] of Object.entries(p)) k in n ? n[k] = v : n.setAttribute(k, v); n.append(...c.filter(x => x != null)); return n; };
const bt = (t, f, c = '') => el('button', { type: 'button', onclick: f, className: c, textContent: t });
const nr = (x, z = 1) => x.toFixed(z).replace('.', ',');
let D = null, R = null, cam = null, rtA, rtB, comp = null, M = null, raf = 0;

function pagina() {
  if (D) return; const q = id => D.r.querySelector('#' + id); D = { r: el('div', { id: 'mic', hidden: true }) };
  D.r.innerHTML = `<div id="mic-fund"><canvas id="mic-cv" tabindex="0" aria-label="Scenă 3D animată. Trage pentru a roti, ciupește sau folosește rotița pentru a coborî sau a urca un nivel."></canvas></div><div id="mic-et" aria-hidden="true"></div>
<div id="mic-sus"><div><p id="mic-niv"></p><h2 id="mic-tit"></h2></div><button type="button" id="mic-info" aria-expanded="false" title="Surse și ce simplifică">Surse</button><button type="button" id="mic-x" aria-label="Închide microscopul">×</button></div>
<div id="mic-sc" aria-hidden="true"><i></i><span></span></div><figure id="mic-gr" hidden><canvas width="440" height="190"></canvas><figcaption></figcaption></figure>
<aside id="mic-surse" hidden></aside>
<div id="mic-jos"><p id="mic-faza" aria-live="polite"></p><div id="mic-timp"><button type="button" id="mic-joaca" aria-label="Pauză"></button><input type="range" id="mic-poz" min="0" max="1000" value="0" aria-label="Momentul din animație"><button type="button" id="mic-vit" title="Viteza animației">1×</button></div><div id="mic-cmd"></div><nav id="mic-rail" aria-label="Nivelul de mărire"></nav></div><div id="mic-inc" role="status" hidden>Se pregătește nivelul…</div>`;
  document.body.append(D.r); for (const k of ['fund', 'cv', 'et', 'niv', 'tit', 'info', 'x', 'sc', 'gr', 'surse', 'faza', 'joaca', 'poz', 'vit', 'cmd', 'rail', 'inc', 'jos', 'timp']) D[k] = q('mic-' + k);
  D.x.onclick = inchide; D.info.onclick = () => { D.surse.hidden = !D.surse.hidden; D.info.setAttribute('aria-expanded', String(!D.surse.hidden)); };
  D.joaca.onclick = () => joaca(!M.joaca); D.vit.onclick = () => { M.vit = M.vit === 1 ? .5 : M.vit === .5 ? .25 : 1; D.vit.textContent = { 1: '1×', .5: '½×', .25: '¼×' }[M.vit]; };
  D.poz.oninput = () => { const n = nivel(); joaca(false); M.faza[n + 1] = D.poz.value / 1000; };
  const P = new Map(); let d0 = 0, u0 = 0; const cv = D.cv;
  cv.addEventListener('pointerdown', e => { P.set(e.pointerId, [e.clientX, e.clientY]); try { cv.setPointerCapture(e.pointerId); } catch {} if (P.size === 2) { const [a, b] = [...P.values()]; d0 = Math.hypot(a[0] - b[0], a[1] - b[1]); u0 = M.u; } });
  cv.addEventListener('pointermove', e => { const a = P.get(e.pointerId); if (!a || !M) return; if (P.size === 1) { M.yT += (e.clientX - a[0]) * .0075; M.pT = taie(M.pT + (e.clientY - a[1]) * .006, -1.25, 1.35); } P.set(e.pointerId, [e.clientX, e.clientY]); if (P.size === 2) { const [p, q2] = [...P.values()], d = Math.hypot(p[0] - q2[0], p[1] - q2[1]); liber(u0 + Math.log2(d / d0) * .55); } });
  const gata = e => { P.delete(e.pointerId); if (P.size < 2 && M) M.atins = performance.now(); }; cv.addEventListener('pointerup', gata); cv.addEventListener('pointercancel', gata);
  cv.addEventListener('wheel', e => { e.preventDefault(); if (M) liber(M.uT - Math.sign(e.deltaY) * Math.min(.12, Math.abs(e.deltaY) * .0011)); }, { passive: false });
  addEventListener('keydown', e => { if (!M || /INPUT|SELECT/.test(e.target.tagName) && e.key !== 'Escape') return; if (e.key === 'Escape') inchide(); else if (e.key === '+' || e.key === '=' || e.key === 'PageDown') mergi(nivel() + 1); else if (e.key === '-' || e.key === 'PageUp') mergi(nivel() - 1); else if (e.key === ' ' && e.target.tagName !== 'BUTTON') { e.preventDefault(); joaca(!M.joaca); } else if (e.key === 'ArrowLeft') M.yT -= .2; else if (e.key === 'ArrowRight') M.yT += .2; });
  addEventListener('resize', () => M && dim());
}
function pregateste() {
  if (R) return; R = new THREE.WebGLRenderer({ canvas: D.cv, antialias: true, alpha: true, powerPreference: 'high-performance' }); R.setClearColor(0, 0); cam = new THREE.PerspectiveCamera(32, 1, .05, 400);
  const o = { type: THREE.HalfFloatType, samples: MOBIL ? 2 : 4 }; rtA = new THREE.WebGLRenderTarget(4, 4, o); rtB = new THREE.WebGLRenderTarget(4, 4, o);
  comp = { s: new THREE.Scene(), c: new THREE.OrthographicCamera(-1, 1, 1, -1, 0, 1), m: new THREE.ShaderMaterial({ depthTest: false, depthWrite: false, transparent: true, blending: THREE.CustomBlending, blendSrc: THREE.OneFactor, blendDst: THREE.OneMinusSrcAlphaFactor, uniforms: { a: { value: rtA.texture }, b: { value: rtB.texture }, wa: { value: 1 }, wb: { value: 0 } }, vertexShader: 'varying vec2 q; void main(){ q=uv; gl_Position=vec4(position.xy,0.,1.); }', fragmentShader: 'varying vec2 q; uniform sampler2D a,b; uniform float wa,wb; void main(){ vec4 x=texture2D(a,q)*wa, y=texture2D(b,q)*wb; gl_FragColor=y+x*(1.-y.a);\n#include <colorspace_fragment>\n}' }) }; const m = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), comp.m); m.frustumCulled = false; comp.s.add(m);
}
function dim() { M.dpr = M.dpr || Math.min(MOBIL ? 2 : devicePixelRatio || 1, 2); R.setPixelRatio(M.dpr); R.setSize(innerWidth, innerHeight, false); const w = Math.round(innerWidth * M.dpr), h = Math.round(innerHeight * M.dpr); rtA.setSize(w, h); rtB.setSize(w, h); cam.aspect = innerWidth / innerHeight; M.jos = D.jos.offsetHeight; const lib = innerHeight - 64 - M.jos; const sus = 64 + lib / 2 - innerHeight / 2; cam.setViewOffset(innerWidth, innerHeight, 0, -sus, innerWidth, innerHeight); cam.updateProjectionMatrix(); const f = Math.tan(cam.fov * Math.PI / 360) * 2; M.dist = Math.max(20.5 / (f * lib / innerHeight), 15.5 / (f * cam.aspect)); }

/* ultimul nivel posibil: unele molecule nu au un ligand legat în structură */
const ultim = () => M.L.length - 1 - (M.L[M.L.length - 1].d[0] === 'sit' && FARA_SIT.has(M.var?.receptor?.mol) ? 1 : 0);
const nivel = () => Math.round(M.uT);
const liber = u => { M.uT = taie(u, M.anat ? -1 : 0, ultim()); M.zbor = null; M.atins = performance.now(); };
function mergi(n, dur) { n = taie(n, M.anat ? -1 : 0, ultim()); M.zbor = { a: M.u, b: n, t: performance.now(), d: calm.matches ? 1 : dur || (900 + 1000 * Math.abs(n - M.u)) }; M.uT = n; interfata(); }
function joaca(b) { M.joaca = b; D.joaca.innerHTML = b ? '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M8 5v14M16 5v14"/></svg>' : '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M7 5l12 7-12 7z"/></svg>'; D.joaca.setAttribute('aria-label', b ? 'Pauză' : 'Pornește'); }

/* construiește un nivel la nevoie */
function aduNivel(i) {
  const L = M?.L[i]; if (!L || L.s || L.p) return L?.p; const m = M; L.p = (async () => { const [tip, par] = L.d, p = { ...par, ...(m.var?.[tip] || (tip === 'sit' && m.var?.receptor) || {}) }, s = tip === 'tesut' ? await TESUT[p.tip](p) : await FAB[tip](p); if (M !== m || !s) return null; const S = new THREE.Scene(); lumini(S); L.par = new THREE.Group(); L.par.add(s.grup); S.add(L.par); s.scena = S; s.par = p; const u = m.L[i + 1]?.d[0]; if (tip === 'tesut' && u !== 'neuron') s.raport = Math.min(.12, Math.max(.05, s.raport)); L.s = s; if (Math.round(m.uT) === i) interfata(); return s; })().catch(e => { console.error('microscop', L.d[0], e); L.p = null; L.er = true; }); return L.p;
}
function elibereaza(i) { const L = M.L[i]; if (L?.s) { arunca(L.s.scena); L.s = null; } if (L) L.p = null; }

const fundal = { n: -9 };
export async function deschide(id, titlu, pag) {
  const T = traseu(id, pag); if (!T) return; pagina(); if (M) inchide(); const N = window.NeuroAtlas;
  M = { id, titlu, pag, T, L: T.niveluri.map(d => ({ d })), u: -1, uT: -1, y: .5, yT: .5, p: .16, pT: .16, faza: Array(T.niveluri.length + 1).fill(0), t: 0, vit: 1, joaca: true, S: { conc: .8, med: 1, boala: .75, faza0: 0 }, Sv: { conc: .8, med: T.med0 ?? 1, boala: T.anat.etape ? .02 : .75 }, var: T.variante?.[0]?.par, vi: 0, atins: -1e9, ultim: 0 };
  document.body.classList.add('mic-on'); D.r.hidden = false; D.fund.style.opacity = 0; D.surse.hidden = true; D.info.setAttribute('aria-expanded', 'false'); D.vit.textContent = '1×'; pregateste(); joaca(!calm.matches); interfata(); dim();
  const m = M; M.anat = N ? new Anatomie(T.anat, calm.matches) : null; if (!M.anat) M.u = M.uT = 0; raf = requestAnimationFrame(cadru); aduNivel(0);
  if (M.anat) { D.inc.hidden = false; D.inc.textContent = 'Se încarcă structurile din model…'; await M.anat.porneste().catch(e => console.error(e)); if (M !== m) return; D.inc.hidden = true; }
  M.gata = true;
  interfata(); if (T.anat.etape && !T.anat.simultan) { M.crestere = performance.now(); return; }
  const tinta = T.start ?? 0; m.auto = setTimeout(async () => { if (M !== m || m.uT !== -1) return; await aduNivel(0); if (M === m && m.uT === -1) mergi(0, 2600); }, calm.matches ? 200 : 2100);
}
export function inchide() { if (!M) return; cancelAnimationFrame(raf); clearTimeout(M.auto); M.L.forEach((_, i) => elibereaza(i)); M.anat?.gata(); M = null; D.r.hidden = true; D.et.replaceChildren(); document.body.classList.remove('mic-on'); window.dispatchEvent(new Event('resize')); }

/* ---------- interfața ---------- */
const seg = (L, i, f, nume) => { const g = el('div', { className: 'seg', role: 'group', 'aria-label': nume }); L.forEach((t, k) => { const b = bt(t, () => { f(k); [...g.children].forEach((x, j) => x.setAttribute('aria-pressed', String(j === k))); }); b.setAttribute('aria-pressed', String(k === i)); g.append(b); }); return g; };
const glis = (nume, cheie, a, b) => { const o = el('output', {}), i = el('input', { type: 'range', min: 0, max: 100, value: Math.round(M.Sv[cheie] * 100), 'aria-label': nume }), s = () => { o.textContent = i.value < 4 ? a : i.value > 96 ? b : i.value + ' %'; }; i.oninput = () => { M.Sv[cheie] = i.value / 100; M.crestere = 0; s(); }; s(); return el('label', { className: 'mic-gl' }, el('span', {}, nume, o), i); };
function interfata() {
  if (!M) return; const n = nivel(), an = n < 0, L = M.L[n], s = L?.s, T = M.T, p = s?.par || L?.d[1] || {}, tip = L?.d[0];
  D.tit.textContent = an ? (T.anat.titlu || M.titlu) : s?.titlu || M.titlu; D.niv.textContent = an ? 'Modelul anatomic' : `${M.titlu} · ${NUME[tip]}`; M.ux = n; D.r.dataset.niv = an ? 'anat' : 'mic';
  D.rail.replaceChildren(...['Anatomie', ...M.L.slice(0, ultim() + 1).map(l => NUME[l.d[0]])].flatMap((t, i) => { if (!i && !M.anat && window.NeuroAtlas === undefined) return []; const b = bt(t, () => mergi(i - 1)); b.setAttribute('aria-current', String(i - 1 === n)); return [b]; })); D.rail.querySelector('[aria-current=true]')?.scrollIntoView({ block: 'nearest', inline: 'center' });
  const c = []; const med = p.med || (tip === 'sinapsa' || tip === 'receptor') && p.med, bol = an ? T.anat.etape && !T.anat.simultan : p.boala;
  if (T.variante?.length > 1 && (tip === 'receptor' || tip === 'sit' || tip === 'sinapsa' || tip === 'membrana')) { const x = el('select', { className: 'pr-sel', 'aria-label': 'Alege substanța sau receptorul' }, ...T.variante.map((v, i) => el('option', { value: i, textContent: v.nume }))); x.value = M.vi; x.onchange = () => { M.vi = +x.value; M.var = T.variante[M.vi].par; if (nivel() > ultim()) mergi(ultim(), 700); const k = nivel(); M.L.forEach((l, i) => { if (['receptor', 'sit', 'sinapsa', 'membrana'].includes(l.d[0])) elibereaza(i); }); M.faza[k + 1] = 0; aduNivel(k); interfata(); }; c.push(x); }
  if (med && tip !== 'sit') c.push(seg(['Fără', med.nume], M.Sv.med > .5 ? 1 : 0, k => { M.Sv.med = k; }, 'Medicament'));
  if (bol) c.push(glis(an ? T.anat.scala || 'Stadiul bolii' : 'Severitatea bolii', 'boala', an ? 'început' : 'normal', an ? 'final' : 'sever'));
  if (tip === 'sinapsa') c.push(glis('Transmițător eliberat', 'conc', 'deloc', 'maxim')); else if (tip === 'receptor' && s?.mol && (s.mol.tip === 'canal' && !p.voltaj && s.mol.liganzi.length)) c.push(glis('Agonist legat', 'conc', 'deloc', 'maxim'));
  D.cmd.replaceChildren(...c); D.cmd.hidden = !c.length;
  const sr = an ? (T.anat.surse || []) : s?.surse || [], mol = s?.mol; D.surse.replaceChildren(el('h3', { textContent: 'Ce simplifică' }), el('p', { textContent: an ? (T.anat.nota || 'Structurile sunt cele din modelul anatomic. Punctele luminoase arată direcția semnalului, nu viteza lui reală.') : [s?.nota, p.extra].filter(Boolean).join(' ') || 'Schemă.' }), el('h3', { textContent: 'Surse' }), el('ul', {}, ...[...(mol ? [[`Protein Data Bank ${mol.pdb}`, `https://www.rcsb.org/structure/${mol.pdb}`], ...(mol.inactiv ? [[`Protein Data Bank ${mol.inactiv.pdb}, forma inactivă`, `https://www.rcsb.org/structure/${mol.inactiv.pdb}`]] : []), ['Orientarea în membrană: baza OPM', 'https://opm.phar.umich.edu/']] : []), ...sr].map(([t, u]) => el('li', {}, u ? el('a', { href: u, target: '_blank', rel: 'noopener', textContent: t }) : t))), sr.length || mol ? '' : el('p', { textContent: 'Afirmațiile din pagina subiectului au sursele lor. Această scenă este o schemă, fără măsurători proprii.' }));
  grafic(s, true); D.poz.disabled = an && !T.anat.simultan; D.timp.style.display = an && !T.anat.simultan ? 'none' : ''; const jos = D.jos.offsetHeight; if (jos !== M.jos) dim();
}
/* graficul mic: potențialul de membrană sau fracția de receptori deschiși, cu cursorul pe momentul din scenă */
function grafic(s, nou) {
  const c = s && (s.curbaV ? { x: s.curbaV.t.filter(t => t <= TPA), y: s.curbaV.v, nume: 'Potențialul de membrană, mV', y0: -95, y1: 45, f: v => v - 65, cul: '#c98500', un: 'ms' } : s.trasa ? { x: PA().s.t, y: PA().s.v, nume: 'Potențialul la corpul celular, mV', y0: -95, y1: 45, f: v => v - 65, cul: '#c98500', un: 'ms' } : s.curbaR ? { x: s.curbaR.t, y: s.curbaR.y, nume: s.curbaR.nume + ', fracție', y0: 0, y1: Math.ceil(s.curbaR.max * 5) / 5, f: v => v, cul: '#1fa3b5', un: 'ms' } : null);
  if (nou) { D.gr.hidden = !c; if (c) D.gr.lastElementChild.textContent = c.nume; } if (!c) return; const cv = D.gr.firstElementChild, g = cv.getContext('2d'), W = 440, H = 190, X0 = 62, Y1 = 162, w = W - X0 - 12, h = Y1 - 14, xm = c.x[c.x.length - 1], px = x => X0 + x / xm * w, py = y => Y1 - (y - c.y0) / (c.y1 - c.y0) * h; g.clearRect(0, 0, W, H); g.font = '20px "JetBrains Mono",monospace'; g.fillStyle = '#93a0b8'; g.strokeStyle = '#1d2740'; g.lineWidth = 2; g.textAlign = 'right'; for (const y of c.y0 < 0 ? [-65, 0, 40] : [0, c.y1 / 2, c.y1]) { g.beginPath(); g.moveTo(X0, py(y)); g.lineTo(W - 12, py(y)); g.stroke(); g.fillText(nr(y, c.y0 < 0 ? 0 : 1).replace('-', '−'), X0 - 8, py(y) + 6); } g.textAlign = 'left'; g.fillText('0', X0, H - 6); g.textAlign = 'right'; g.fillText(Math.round(xm) + ' ' + c.un, W - 12, H - 6);
  g.strokeStyle = c.cul; g.lineWidth = 4; g.lineJoin = 'round'; g.beginPath(); const st = Math.max(1, Math.floor(c.x.length / 300)); for (let i = 0; i < c.x.length; i += st) i ? g.lineTo(px(c.x[i]), py(c.f(c.y[i]))) : g.moveTo(px(0), py(c.f(c.y[0]))); g.stroke(); const f = M.faza[nivel() + 1], ms = s.ms ? s.ms(f) : f < .4 ? 0 : (f - .4) / .5 * xm; if (ms >= 0 && ms <= xm) { const i = Math.min(c.x.length - 1, Math.floor(ms / xm * (c.x.length - 1))); g.fillStyle = '#fff'; g.beginPath(); g.arc(px(ms), py(c.f(c.y[i])), 7, 0, 7); g.fill(); }
}

/* ---------- etichete ---------- */
const pv = V(); let el0 = [];
function etichete(L, mat, op, an) {
  const S = an ? { etichete: x => M.anat.etichete(x) } : L?.s, cam2 = an ? M.anat._.cam : cam, nmax = innerWidth < 700 ? 6 : 12, W = innerWidth, H = innerHeight; const C = []; if (S && op > .05) for (const e of S.etichete(M.S)) { const q = typeof e.p === 'function' ? e.p(M.S) : e.p; if (!q) continue; pv.copy(q).applyMatrix4(mat).project(cam2); if (pv.z > 1 || Math.abs(pv.x) > .98) continue; const y = (.5 - pv.y / 2) * H; if (y < 62 || y > H - M.jos - 8) continue; C.push({ e, x: (pv.x / 2 + .5) * W, y, z: pv.z }); }
  C.sort((a, b) => (b.e.imp || 0) - (a.e.imp || 0)); const pus = [], ok = []; for (const c of C) { if (ok.length >= nmax) break; const w = Math.min(W * .5, c.e.text.length * 7.2 + 22), h = 22; let best = null; for (const [dx, dy] of [[14, -h / 2], [-w - 14, -h / 2], [10, -h - 12], [10, 12], [-w - 10, -h - 12], [-w - 10, 12], [14, -h * 2.2], [14, h * 1.4]]) { const x = taie(c.x + dx, 6, W - w - 6), y = c.y + dy; if (y < 60 || y + h > H - M.jos - 4) continue; if (pus.every(p => x + w < p[0] - 3 || x > p[0] + p[2] + 3 || y + h < p[1] - 3 || y > p[1] + p[3] + 3)) { best = [x, y, w, h]; break; } } if (!best) continue; pus.push(best); ok.push([c, best]); }
  while (el0.length < ok.length) { const d = el('div', { className: 'mic-e' }), s = document.createElementNS('http://www.w3.org/2000/svg', 'svg'), l = document.createElementNS('http://www.w3.org/2000/svg', 'line'); s.append(l); const b = el('span'); D.et.append(s, d); d.append(b); el0.push({ d, s, l, b }); if (!d.parentNode) D.et.append(d); }
  el0.forEach((x, i) => { const o = ok[i]; if (!o) { x.d.style.display = x.s.style.display = 'none'; return; } const [c, [bx, by, bw, bh]] = o; if (!x.d.isConnected) D.et.append(x.s, x.d); x.d.style.display = x.s.style.display = ''; x.d.style.transform = `translate(${bx.toFixed(1)}px,${by.toFixed(1)}px)`; x.d.style.opacity = x.s.style.opacity = op; if (x.t !== c.e.text) { x.t = c.e.text; x.b.textContent = c.e.text; } x.d.className = 'mic-e ' + (c.e.cls || ''); const rw = bw; const ex = bx > c.x ? bx + 2 : bx + rw < c.x ? bx + rw - 2 : taie(c.x, bx + 6, bx + 40), ey = by > c.y ? by : by + bh < c.y ? by + bh : by + bh / 2; x.l.setAttribute('x1', c.x); x.l.setAttribute('y1', c.y); x.l.setAttribute('x2', ex); x.l.setAttribute('y2', ey); });
}

/* ---------- cadrul ---------- */
const m4 = new THREE.Matrix4();
function cadru(acum) {
  raf = requestAnimationFrame(cadru); if (!M || document.hidden) return; const dt = Math.min(.1, (acum - (M.ultim || acum)) / 1000); masoara(acum - M.ultim); M.ultim = acum; const S = M.S; M.t += M.joaca ? dt * M.vit : 0;
  if (M.crestere) { M.Sv.boala = taie((acum - M.crestere - 900) / 7000, .02, 1); const i = D.cmd.querySelector('input'); if (i) { i.value = M.Sv.boala * 100; i.parentNode.querySelector('output').textContent = Math.round(M.Sv.boala * 100) + ' %'; } if (M.Sv.boala >= 1) M.crestere = 0; }
  for (const k of ['conc', 'med', 'boala']) S[k] += (M.Sv[k] - S[k]) * Math.min(1, dt * 6);
  /* zborul între niveluri; așteaptă să fie gata scena următoare */
  if (M.zbor) { const z = M.zbor, sus = Math.floor(Math.max(M.u, -1) + (z.b > z.a ? 1.0001 : -.0001)), nec = taie(z.b > z.a ? sus : Math.floor(M.u + .0001), 0, ultim()); aduNivel(nec); if (!M.L[nec].s && !M.L[nec].er && z.b !== -1) { z.t += acum - (z.vaz || acum); z.vaz = acum; D.inc.hidden = false; D.inc.textContent = 'Se pregătește nivelul…'; } else { z.vaz = acum; if (!D.inc.hidden) D.inc.hidden = true; const k = taie((acum - z.t) / z.d), n = Math.max(1, Math.abs(z.b - z.a)); M.u = lin(z.a, z.b, n > 1.5 ? (pas(0, 1, k) + k) / 2 : pas(0, 1, k)); if (k >= 1) { M.u = z.b; M.zbor = null; } } }
  else { if (M.gata && !D.inc.hidden) D.inc.hidden = true; const inact = acum - M.atins > 700; if (inact && Math.abs(M.uT - Math.round(M.uT)) > .001) { const f = M.uT - Math.floor(M.uT); if (f > .28 || M.uT < 0) M.uT += (Math.round(M.uT) - M.uT) * Math.min(1, dt * 4); } M.u += (M.uT - M.u) * Math.min(1, dt * 9); if (Math.abs(M.uT - M.u) < .0008) M.u = M.uT; }
  if (nivel() !== M.ux) interfata(); const u = M.u, i = Math.max(-1, Math.floor(u + 1e-6)), f = u - i;
  /* modelul anatomic */
  if (M.anat) { if (u > -.999 && !M.plecat) { M.plecat = true; M.anat.pleaca(); } if (M.plecat && u < 0) M.anat.apropie(taie(u + 1)); if (u <= -.999 && M.plecat) { M.plecat = false; M.anat.apropie(0); } if (u < -.4) { S.faza0 = M.faza[0]; M.anat.pas(M.t, S, u <= -.999); } }
  D.fund.style.opacity = i < 0 ? pas(.45, .95, f) : 1; D.r.dataset.trece = u < -.5 ? '1' : '';
  const n = nivel(), a = i < 0 ? null : M.L[i], b = f > 1e-4 || i < 0 ? M.L[i + 1] : null; if (i >= 0) aduNivel(i); if (b) aduNivel(i + 1); if (M.joaca && !M.zbor && i >= 0 && f < .02 && M.L[i].s && M.faza[i + 1] > .15) i + 1 <= ultim() && aduNivel(i + 1); M.L.forEach((_, k) => { if (Math.abs(k - u) > 2.6) elibereaza(k); });
  M.y += (M.yT - M.y) * Math.min(1, dt * 10); M.p += (M.pT - M.p) * Math.min(1, dt * 10); if (M.joaca && !calm.matches) M.yT += Math.sin(acum * .00022) * .0006; const ds = M.dist; cam.position.set(Math.sin(M.y) * Math.cos(M.p) * ds, Math.sin(M.p) * ds, Math.cos(M.y) * Math.cos(M.p) * ds); cam.lookAt(0, 0, 0); cam.near = .08; cam.far = ds + 160; cam.updateProjectionMatrix(); cam.updateMatrixWorld();
  const ani = (L, k, activ) => { if (!L?.s) return; if (M.joaca && activ) M.faza[k + 1] = (M.faza[k + 1] + dt * M.vit / L.s.durata) % 1; L.s.pas(M.faza[k + 1], M.t, S); };
  if (n < 0) { if (M.joaca) M.faza[0] = (M.faza[0] + dt * M.vit / 12) % 1; }
  let fa = 0, e = 0; if (a?.s) { const r = a.s.raport, z = a.s.tinta || V(); fa = 1; const k = Math.pow(r, -f), w = pas(0, 1, f); a.par.scale.setScalar(k); a.par.position.copy(z).multiplyScalar((1 - w)).addScaledVector(z, -k); ani(a, i, f < .5); a.s.taie?.(-a.par.position.clone().applyMatrix4(cam.matrixWorldInverse).z - 1.2 * k); fa = 1 - pas(.45, .85, f); a.par.updateMatrixWorld(true); }
  if (b?.s) { const r = i < 0 ? .06 : a?.s?.raport || .06, z = i < 0 ? V() : a?.s?.tinta || V(), k = Math.pow(r, 1 - f), w = pas(0, 1, f); b.par.scale.setScalar(k); b.par.position.copy(z).multiplyScalar(i < 0 ? 0 : 1 - w); ani(b, i + 1, f >= .5); const c = b.par.position.clone().applyMatrix4(cam.matrixWorldInverse); b.s.taie?.(-c.z - 1.2 * k); e = i < 0 ? pas(.4, .8, f) : pas(.18, .5, f); b.par.updateMatrixWorld(true); }
  if (a?.s && b?.s && f > .002) { R.setRenderTarget(rtA); R.clear(); if (fa > 0) R.render(a.s.scena, cam); R.setRenderTarget(rtB); R.clear(); if (e > 0) R.render(b.s.scena, cam); R.setRenderTarget(null); comp.m.uniforms.wa.value = fa; comp.m.uniforms.wb.value = e; R.clear(); R.render(comp.s, comp.c); } else { const x = f > .5 || i < 0 ? b : a; if (x?.s) R.render(x.s.scena, cam); else R.clear(); }
  const act = f > .5 ? b : a, oe = f > .5 ? pas(.82, 1, f) : 1 - pas(.02, .2, f); if (n < 0 && u < -.9 && M.anat && !M.anat.zb && M.anat.lista) etichete(null, m4.identity(), 1, true); else etichete(act, act?.s ? act.par.matrixWorld : m4, act ? oe : 0);
  const s = act?.s; if (n >= 0 && s && act === M.L[n]) { const q = M.faza[n + 1]; const fz = S.med > .5 ? s.fazeMed || s.faze : s.fazeFara || s.faze; let t = fz[0]; for (const x of fz) if (q >= x[0]) t = x; text(t[1]); if (document.activeElement !== D.poz || M.joaca) D.poz.value = q * 1000; const pe = innerHeight / (Math.tan(cam.fov * Math.PI / 360) * 2 * ds), un = s.scara / 10, [v, l] = scara(un, pe, s.unit); D.sc.firstElementChild.style.width = l + 'px'; D.sc.lastElementChild.textContent = v; grafic(s); }
  else if (n < 0) { const et = M.T.anat.etape; if (et) { const k = M.T.anat.simultan ? Math.floor(M.faza[0] * et.length) : Math.min(et.length - 1, Math.floor(S.boala * et.length)); text(et[k].nume); } else text(M.T.anat.text || 'Structura din model. Coborâm în ea.'); D.poz.value = M.faza[0] * 1000; }
}
let ultT = ''; function text(t) { if (t !== ultT) { ultT = t; D.faza.textContent = t; if (M && D.jos.offsetHeight !== M.jos) dim(); } }
/* bara de scară: un este câte unități de lungime are o unitate de scenă */
function scara(un, pe, unit) { const mic = { 'Å': ['Å', 1, [['nm', 10]]], nm: ['nm', 1, [['µm', 1000]]], 'µm': ['µm', 1, [['mm', 1000], ['nm', .001]]] }[unit]; const t = 90 / pe * un; let p = 10 ** Math.floor(Math.log10(t)), v = p; for (const k of [1, 2, 5]) if (k * p <= t) v = k * p; let x = v, n = mic[0]; for (const [m, q] of mic[2]) if (q > 1 ? v >= q : v < 1) { x = v / q; n = m; } return [String(+x.toPrecision(3)).replace('.', ',') + ' ' + n, v / un * pe]; }
/* telefonul care nu ține pasul primește o rezoluție mai mică */
function masoara(ms) { if (ms > 400) return; M.lent = Math.max(0, (M.lent || 0) + (ms > 34 ? 1 : -.4)); if (M.lent > 28 && M.dpr > 1) { M.dpr = Math.max(1, M.dpr * .78); M.lent = 0; dim(); } }

window.Microscop = { deschide, inchide, mergi: n => M && mergi(n), stare: () => M, are: traseu };
