/* Ambientul: muzica și galaxia care o urmează. Muzica este compusă de construire/ambient/compune.py; partitura.json spune, pentru fiecare moment,
   cât de tare este fiecare strat și când sună fiecare clopot, deci imaginea urmează sunetul real, nu o estimare.
   Pornește la prima atingere (browserele nu permit sunet înainte), scade cât vorbește naratorul și se oprește când pagina nu este vizibilă. */
import * as voce from './microscop/voce.js';
import { Galaxie } from './galaxie.js';

const BAZA = new URL('../date/ambient/', import.meta.url).href, CHEIE = 'na-ambient', calm = matchMedia('(prefers-reduced-motion:reduce)'), telefon = matchMedia('(pointer:coarse)').matches;
const pref = { m: true, v: .7, g: true, t: 0 }; try { Object.assign(pref, JSON.parse(localStorage.getItem(CHEIE))); } catch {}
const tine = () => { try { localStorage.setItem(CHEIE, JSON.stringify(pref)); } catch {} };
const muta = (a, b, k) => a + (b - a) * k, taie = (x, a = 0, b = 1) => Math.min(b, Math.max(a, x));

/* ---------- partitura ---------- */
let P = null; fetch(BAZA + 'partitura.json').then(r => r.json()).then(j => { for (const k in j.straturi) j.straturi[k] = Uint8Array.from(atob(j.straturi[k]), c => c.charCodeAt(0)); j.jos = Math.min(...j.stele.map(e => e[1])); j.sus = Math.max(...j.stele.map(e => e[1])); P = j; }).catch(e => console.warn('ambient: fără partitură', e));
/* după reluare, coada piesei se aude peste începutul ei, deci se adună și aici */
const strat = (k, t) => { const a = P.straturi[k], L = P.durata * P.pe_secunda, f = t * P.pe_secunda, i = Math.floor(f), v = j => (a[j] || 0) + (reluat && a[j + L] || 0); return taie(muta(v(i), v(i + 1), f - i) / 255); };

/* ---------- muzica ---------- */
let A = [], activ = 0, merge = false, vol = 0, tinta = 0, reluat = false, blocat = false, cere = false;
const sursa = () => { const a = new Audio(); return a.canPlayType('audio/ogg; codecs="opus"') ? 'muzica.ogg' : 'muzica.mp3'; };
function faSunet() {
  if (A.length) return; const s = BAZA + sursa();
  A = [0, 1].map(i => { const a = new Audio(); a.preload = 'none'; a.src = s; a.volume = 0;
    a.addEventListener('pause', () => { if (merge && i === activ && !a.ended && !document.hidden && !a.eu) { merge = false; arata(); } });          /* oprită din notificarea telefonului sau din căști */
    a.addEventListener('error', () => { if (i === activ && merge) { merge = false; spune('Muzica nu s-a putut încărca. Verifică internetul și pornește-o din nou.'); arata(); } }); return a; });
}
const opreste = a => { a.eu = true; a.pause(); setTimeout(() => { a.eu = false; }, 50); };
async function porneste() {
  faSunet(); const a = A[activ]; if (merge && !a.paused) return true; if (cere) return false; cere = true; arata();
  try { if (!a.currentTime && pref.t > 1) a.currentTime = pref.t; vol = 0; a.volume = 0; await a.play(); merge = true; blocat = false; spune(''); }
  catch (e) { merge = false; blocat = e.name === 'NotAllowedError'; if (!blocat && e.name !== 'AbortError') spune('Muzica nu a pornit: ' + e.name + '.'); }
  cere = false; if (merge && !pref.m) { merge = false; opreste(a); }                              /* oprită cât se încărca */
  if (merge && 'mediaSession' in navigator) try { navigator.mediaSession.metadata = new MediaMetadata({ title: 'Ambient', artist: 'Atlas 3D al sistemului nervos' }); navigator.mediaSession.setActionHandler('play', () => comutaMuzica(true)); navigator.mediaSession.setActionHandler('pause', () => comutaMuzica(false)); } catch {}
  arata(); return merge;
}
function comutaMuzica(da) { pref.m = da; tine(); if (da) porneste(); else { merge = false; arata(); } }
/* volumul se schimbă lin; tot aici se pornește reluarea, peste coada piesei */
let ultV = performance.now();
setInterval(() => {
  if (!A.length) return; const acum = performance.now(), dt = Math.min(.5, (acum - ultV) / 1000), a = A[activ], b = A[1 - activ]; ultV = acum;
  const vorba = voce.vorbeste?.() || window.speechSynthesis?.speaking; tinta = merge ? pref.v ** 2 * (vorba ? .34 : 1) : 0;
  vol = muta(vol, tinta, 1 - Math.exp(-dt / (!merge ? .35 : vorba ? .3 : vol < tinta * .6 ? 2.6 : 1.1))); if (!merge && !cere && vol < .004) { vol = 0; A.forEach(x => !x.paused && opreste(x)); }
  for (const x of A) x.volume = taie(vol); if (!merge || !P) return; pref.t = Math.round(a.currentTime);
  if (a.currentTime > P.durata - 25 && b.preload === 'none') { b.preload = 'auto'; b.load(); }
  if (a.currentTime >= P.durata) { b.currentTime = 0; b.play().then(() => { activ = 1 - activ; reluat = true; iS = iF = iV = 0; a.preload = 'none'; }).catch(() => {}); if (b.readyState < 2 && a.ended) a.currentTime = 0; }
}, 60);
setInterval(() => merge && tine(), 8000);
document.addEventListener('visibilitychange', () => { if (!A.length) return; if (document.hidden) { tine(); A.forEach(x => { x.reia = merge && !x.paused; if (x.reia) opreste(x); }); } else if (merge) { vol = 0; A.forEach(x => { if (x.reia) x.play().catch(() => { merge = false; arata(); }); }); } });
const GEST = ['pointerup', 'click', 'keydown', 'touchend'], gest = e => { if (!pref.m || merge) return gata(); if (e.target?.closest?.('#amb,.amb-b')) return; porneste().then(d => d && gata()); }, gata = () => GEST.forEach(t => removeEventListener(t, gest, true)); GEST.forEach(t => addEventListener(t, gest, true));

/* ---------- galaxia ---------- */
let G = null, cv = null, raf = 0, ultim = 0, ultT = -1, iS = 0, iF = 0, iV = 0, apas = false, rar = 0, incet = 0, tv = 99, calmat = 0;
const M = { adanc: .35, pad: .35, voce: .2, vant: .2, nuanta: .1, val: 0, valR: 0 };
addEventListener('pointerdown', e => { if (e.target?.id === 'scena' || e.target?.id === 'mic-cv') apas = true; }, true); for (const t of ['pointerup', 'pointercancel']) addEventListener(t, () => { apas = false; }, true);
function stare(dt, acum) {
  const a = A[activ], suna = merge && P && a && !a.paused, k = 1 - Math.exp(-dt / .28);
  if (!suna) { const s = acum / 1000, o = (p, f) => .5 + .5 * Math.sin(s / p + f), q = 1 - Math.exp(-dt / 2.5); M.adanc = muta(M.adanc, .2 + .15 * o(7, 0), q); M.pad = muta(M.pad, .2 + .12 * o(11, 1), q); M.voce = muta(M.voce, .12 + .1 * o(17, 2), q); M.vant = muta(M.vant, .15, q); M.val *= Math.exp(-dt); ultT = -1; return; }
  const t = a.currentTime; for (const x of ['adanc', 'pad', 'voce', 'vant']) M[x] = muta(M[x], strat(x, t), k);
  const c = t / P.acord, i = Math.floor(c) % P.nuante.length, f = taie((c - Math.floor(c)) * P.acord / 10); M.nuanta = muta(M.nuanta, muta(P.nuante[(i + P.nuante.length - 1) % P.nuante.length], P.nuante[i], f * f * (3 - 2 * f)), 1 - Math.exp(-dt / 1.5));
  if (ultT < 0 || Math.abs(t - ultT) > 1.5) { iS = P.stele.findIndex(e => e[0] >= t); iF = P.fluiere.findIndex(e => e[0] >= t); iV = P.valuri.findIndex(e => e >= t); if (iS < 0) iS = P.stele.length; if (iF < 0) iF = P.fluiere.length; if (iV < 0) iV = P.valuri.length; }
  while (iS < P.stele.length && P.stele[iS][0] <= t) { const e = P.stele[iS++]; G.clopot(e[3], taie((e[1] - P.jos) / (P.sus - P.jos)), e[2], M.nuanta); }
  while (iF < P.fluiere.length && P.fluiere[iF][0] <= t) { const e = P.fluiere[iF++]; G.dara(e[2], e[1]); }
  while (iV < P.valuri.length && P.valuri[iV] <= t) { iV++; tv = 0; }
  tv += dt; M.val = Math.min(1, tv / 1.1) ** 2 * Math.exp(-tv / 3.4) * 1.25; M.valR = .06 + .17 * tv; ultT = t;
}
function paralaxa() { const n = window.NeuroAtlas?._, m = document.body.classList.contains('mic-on'); if (!n || m) return PX; const d = n.cam.position, c = n.ctl.target, x = d.x - c.x, y = d.y - c.y, z = d.z - c.z, r = Math.hypot(x, y, z) || 1, q = Math.hypot(x, z) / r; PX[0] = muta(PX[0], .13 * q * x / (Math.hypot(x, z) || 1), .25); PX[1] = muta(PX[1], .11 * y / r, .25); return PX; }
const PX = [0, 0];
function adancime() { /* în simulatoare, când scena acoperă tot atlasul, galaxia se vede stins și în spatele ei */
  const f = document.getElementById('mic-fund'), mic = document.body.classList.contains('mic-on') && f && f.style.opacity === '1'; if (mic !== document.body.classList.contains('amb-mic')) document.body.classList.toggle('amb-mic', !!mic);
}
function cadru(acum) {
  raf = requestAnimationFrame(cadru); if (document.hidden) { ultim = 0; return; } adancime(); const mic = document.body.classList.contains('mic-on');
  /* 30 de cadre pe secundă ajung pentru o mișcare atât de lentă; mai rare cât se rotește modelul, în simulatoare și pe un telefon lent */
  const per = (apas && telefon || mic && telefon || rar ? 62 : 31) * (merge ? 1 : 1.25); if (acum - ultim < per - 3) return; const dt = ultim ? Math.min(.2, (acum - ultim) / 1000) : .033;
  if (!apas && !mic && ultim) { incet = Math.max(0, incet + (acum - ultim > per * 1.9 ? 1 : -.25)); if (incet > 24 && !rar) { rar = 1; masura(); } } ultim = acum;
  stare(dt, acum); G.pas(dt, M, paralaxa());
}
function masura() { G?.dim(innerWidth, innerHeight, Math.min(rar ? 1 : telefon ? 1.5 : 1.75, devicePixelRatio || 1)); }
function galaxie(da) {
  document.body.classList.toggle('amb-g', da && !!cv); cancelAnimationFrame(raf); raf = 0; if (!da) return;
  if (!cv) { cv = document.createElement('canvas'); cv.id = 'galaxie'; cv.setAttribute('aria-hidden', 'true'); document.body.prepend(cv);
    try { G = new Galaxie(cv); } catch (e) { console.warn('galaxie', e); G = null; cv.className = 'simplu'; }
    cv.addEventListener('webglcontextlost', e => { e.preventDefault(); cancelAnimationFrame(raf); }); cv.addEventListener('webglcontextrestored', () => { G.leg(); masura(); if (pref.g) porneste1(); });
    if (G) fetch(BAZA + 'stele.bin').then(r => r.arrayBuffer()).then(b => { G.puneStele(b); if (calm.matches) G.pas(0, M, PX); }).catch(() => {}); addEventListener('resize', () => { masura(); if (calm.matches && G) G.pas(0, M, PX); }); document.body.classList.add('amb-g'); }
  if (G) { masura(); porneste1(); }
}
const porneste1 = () => { cancelAnimationFrame(raf); ultim = 0; if (calm.matches) { stare(.03, 0); G.pas(0, M, PX); } else raf = requestAnimationFrame(cadru); };
calm.addEventListener('change', () => pref.g && G && porneste1());

/* ---------- comenzi ---------- */
const PICT = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M9 17.500V6l10-2v11.500"/><circle cx="6.500" cy="17.500" r="2.500"/><circle cx="16.500" cy="15.500" r="2.500"/></svg>';
const buton = id => { const b = document.createElement('button'); b.type = 'button'; b.id = id; b.className = 'amb-b'; b.title = 'Muzica și fundalul'; b.setAttribute('aria-haspopup', 'dialog'); b.setAttribute('aria-controls', 'amb'); b.innerHTML = PICT + '<span>Ambient</span>'; b.onclick = e => { e.stopPropagation(); deschide(pan.hidden, b); }; return b; };
const pan = document.createElement('div'); pan.id = 'amb'; pan.hidden = true; pan.setAttribute('role', 'dialog'); pan.setAttribute('aria-label', 'Muzica și fundalul');
pan.innerHTML = `<div class="rand"><span id="amb-lm">Muzică</span><button type="button" class="com" id="amb-m" role="switch" aria-labelledby="amb-lm"><span></span></button></div><label for="amb-v">Volum</label><input type="range" id="amb-v" min="0" max="100"><div class="rand"><span id="amb-lg">Galaxie</span><button type="button" class="com" id="amb-g" role="switch" aria-labelledby="amb-lg"><span></span></button></div><p class="nota" id="amb-n" role="status" hidden></p>`;
const $ = id => pan.querySelector('#' + id); let bt = null;
function spune(t) { const n = $('amb-n'); n.textContent = t; n.hidden = !t; }
function arata() { for (const [id, v] of [['amb-m', merge || cere && pref.m], ['amb-g', pref.g]]) { $(id).dataset.s = v; $(id).setAttribute('aria-checked', v); } $('amb-v').value = Math.round(pref.v * 100); document.body.classList.toggle('amb-suna', merge); }
function deschide(da, b) { pan.hidden = !da; document.querySelectorAll('.amb-b').forEach(x => x.setAttribute('aria-expanded', String(da && x === b))); if (!da) return; bt = b; arata(); const r = b.getBoundingClientRect(); pan.style.top = r.bottom + 8 + 'px'; pan.style.right = Math.max(8, innerWidth - r.right) + 'px'; }
$('amb-m').onclick = () => comutaMuzica(!(merge || cere && pref.m)); $('amb-v').oninput = e => { pref.v = e.target.value / 100; if (vol) vol = pref.v ** 2 * (voce.vorbeste?.() ? .34 : 1); tine(); }; $('amb-g').onclick = () => { pref.g = !pref.g; tine(); galaxie(pref.g); arata(); };
document.body.append(pan); document.getElementById('b-reset')?.before(buton('b-ambient'));
addEventListener('pointerdown', e => { if (!pan.hidden && !e.target.closest?.('#amb,.amb-b')) deschide(false); }, true); addEventListener('keydown', e => { if (e.key === 'Escape' && !pan.hidden) { e.stopImmediatePropagation(); deschide(false); bt?.focus(); } }, true);
/* simulatoarele au bara lor de sus, făcută la prima deschidere */
const laMic = () => { const v = document.getElementById('mic-voce'); if (!v || document.getElementById('mic-ambient')) return !!v; v.before(buton('mic-ambient')); return true; };
if (!laMic()) { const o = new MutationObserver(() => laMic() && o.disconnect()); o.observe(document.body, { childList: true, subtree: true }); }

galaxie(pref.g); arata();
window.NeuroAmbient = { porneste: () => comutaMuzica(true), opreste: () => comutaMuzica(false), stare: () => ({ merge, vol, tinta, blocat, activ, t: A[activ]?.currentTime, ...M }), _: { get G() { return G; }, get A() { return A; }, get P() { return P; }, M, pas: (dt, acum) => { stare(dt, acum); G.pas(dt, M, paralaxa()); }, stai: () => cancelAnimationFrame(raf) } };
