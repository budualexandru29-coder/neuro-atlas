/* Cele cinci perspective peste modelul anatomic: histologie, fiziologie, farmacologie,
   morfopatologie, fiziopatologie. Conținutul stă în date/, aspectul în css/perspective.css.
   Simulările sunt calculate din ecuații, în sim/. */
import './microscop/motor.js';
import { simulatePatch, simulateAxon, HH } from '../sim/hh.js';
import { nernst, ghk } from '../sim/ghk.js';
import { simulateSynapse, RECEPTORS } from '../sim/synapse.js';
import { hill, competitive, pToM } from '../sim/dose.js';
import { basalGanglia } from '../sim/basalGanglia.js';
import { unionizedBase } from '../sim/ionizare.js';

const $ = (id) => document.getElementById(id);
const el = (t, p = {}, ...c) => Object.assign(document.createElement(t), p, { }) && (() => { const n = document.createElement(t); Object.entries(p).forEach(([k, v]) => { if (k === 'dataset') Object.assign(n.dataset, v); else if (k.startsWith('aria') || k === 'role') n.setAttribute(k.replace(/^aria([A-Z])/, (m, a) => 'aria-' + a.toLowerCase()), v); else n[k] = v; }); n.append(...c.filter(x => x != null)); return n; })();
const bt = (text, onclick, cls) => el('button', { type: 'button', onclick, className: cls || '', textContent: text });

const DISC = {
  histologie: { nume: 'Histologie', cul: 'var(--h-ist)' },
  fiziologie: { nume: 'Fiziologie', cul: 'var(--f-ziol)' },
  farmacologie: { nume: 'Farmacologie', cul: 'var(--f-arma)' },
  morfopatologie: { nume: 'Morfopatologie', cul: 'var(--m-orfo)' },
  fiziopatologie: { nume: 'Fiziopatologie', cul: 'var(--f-izpat)' },
};
const CULORI = ['#8f6cf5', '#1fa3b5', '#c98500']; /* validat pe fondul #090c17: ΔE deutan 13,4 */
const mobil = matchMedia('(max-width:820px),(max-height:480px)');

let PAG = null, HARTA = null, SURSE = null, FARMA = null, LAME = null, ALLEN = {}, curent = null, deschis = false;
const norm = (s) => s.toLowerCase().normalize('NFD').replace(/[\u0300-\u036f]/g, '');

/* ---------- date ---------- */
async function date() {
  if (PAG) return true;
  const j = async (u) => (await fetch(u)).json();
  [PAG, HARTA, SURSE, FARMA, LAME] = await Promise.all([j('date/pagini.json'), j('date/harta.json'), j('date/surse.json'), j('date/farmacologie.json'), j('date/lame.json')]);
  return true;
}
const allen = async (id) => (ALLEN[id] ??= (await fetch(`date/allen/${id}.json`)).json());

/* ---------- interfață ---------- */
function construieste() {
  const b = el('button', { type: 'button', id: 'pr-buton', ariaPressed: 'false', title: 'Histologie, fiziologie, farmacologie, morfopatologie, fiziopatologie' });
  b.innerHTML = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4 5.5h7v13H4zM13 5.5h7v13h-7z"/><path d="M4 9.5h7M13 14.5h7"/></svg><span>Subiecte</span>';
  b.onclick = () => comuta();
  $('b-surse').before(b);
  /* pe telefon, subiectele intră în aceeași bară de jos ca celelalte panouri */
  const t = el('button', { type: 'button', role: 'tab', id: 't-perspective', ariaSelected: 'false' });
  t.innerHTML = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4 5.5h7v13H4zM13 5.5h7v13h-7z"/><path d="M4 9.5h7M13 14.5h7"/></svg><span>Subiecte</span>';
  t.onclick = () => comuta();
  $('file').append(t);
  $('file').addEventListener('click', e => { if (e.target.closest('button') !== t && deschis) comuta(false); });
  document.body.append(
    el('aside', { id: 'pr-lista', className: 'pr-pan', hidden: true, ariaLabel: 'Subiectele atlasului' }),
    el('article', { id: 'pr-pag', className: 'pr-pan', hidden: true, ariaLive: 'polite' }));
}

async function comuta(forta) {
  deschis = forta ?? !deschis;
  $('pr-buton').setAttribute('aria-pressed', String(deschis));
  $('t-perspective').setAttribute('aria-selected', String(deschis));
  if (deschis && mobil.matches) { document.querySelectorAll('#file button[data-f]').forEach(b => b.setAttribute('aria-selected', 'false')); $('panou').classList.remove('des'); }
  $('pr-lista').hidden = !deschis;
  if (!deschis) { $('pr-pag').hidden = true; return; }
  await date();
  lista();
}

/* subiectele, grupate pe teme care trec prin mai multe discipline sau pe discipline */
let grup = 'teme';
function lista(filtru = '') {
  const L = $('pr-lista'), f = norm(filtru.trim());
  const cautare = el('input', { type: 'search', id: 'pr-cauta', placeholder: 'Caută: sinapsă, AVC, gută…', ariaLabel: 'Caută un subiect', autocomplete: 'off', value: filtru });
  cautare.oninput = () => { const v = cautare.value, p = cautare.selectionStart; lista(v); const n = $('pr-cauta'); n.focus(); n.setSelectionRange(p, p); };
  const rand = (id, eticheta) => {
    const m = DISC[id.split('/')[0]], b = el('button', { type: 'button', onclick: () => intra(id) }, eticheta ? el('small', { textContent: m.nume }) : null, PAG[id].titlu);
    b.style.setProperty('--cul', m.cul); if (id === curent) b.setAttribute('aria-current', 'true'); return el('li', {}, b);
  };
  const corp = [cautare];
  if (f) {
    const g = HARTA.subiecte.filter(s => norm(s.titlu + ' ' + s.id + ' ' + HARTA.lanturi.filter(l => l.lant.includes(s.id)).map(l => l.tema).join(' ')).includes(f));
    corp.push(g.length ? el('ul', { className: 'pr-fir' }, ...g.map(s => rand(s.id, true))) : el('p', { className: 'pr-mic', textContent: 'Niciun subiect nu se potrivește.' }));
  } else {
    corp.push(el('div', { className: 'seg', role: 'group', ariaLabel: 'Cum sunt grupate subiectele' }, ...[['teme', 'Pe teme'], ['disc', 'Pe discipline']].map(([k, n]) => { const b = bt(n, () => { grup = k; lista(); }); b.setAttribute('aria-pressed', String(grup === k)); return b; })));
    const grupuri = grup === 'teme' ? HARTA.lanturi.map(l => ({ nume: l.tema, ids: l.lant.filter(k => PAG[k]) })) : Object.entries(DISC).map(([d, m]) => ({ nume: m.nume, cul: m.cul, ids: HARTA.subiecte.filter(s => s.disciplina === d).map(s => s.id) }));
    const des = curent ? grupuri.findIndex(g => g.ids.includes(curent)) : -1;
    grupuri.forEach((g, i) => {
      const ul = el('ul', { hidden: i !== des, className: grup === 'teme' ? 'pr-fir' : '' }, ...g.ids.map(k => rand(k, grup === 'teme')));
      const pct = el('span', { className: 'pr-pct', ariaHidden: 'true' }, ...(g.cul ? [g.cul] : [...new Set(g.ids.map(k => DISC[k.split('/')[0]].cul))]).map(c => { const x = el('i'); x.style.setProperty('--cul', c); return x; }));
      const cap = el('button', { type: 'button', ariaExpanded: String(!ul.hidden) }, el('span', { textContent: g.nume }), pct);
      cap.onclick = () => { ul.hidden = !ul.hidden; cap.setAttribute('aria-expanded', String(!ul.hidden)); };
      corp.push(el('section', { className: 'pr-disc' }, cap, ul));
    });
    if (grup === 'teme') corp.push(el('p', { className: 'pr-mic', textContent: 'O temă urmărește același lucru de la normal la boală și tratament. Punctele colorate arată disciplinele prin care trece.' }));
  }
  L.replaceChildren(el('h2', { textContent: 'Subiecte' }), ...corp);
}

/* ---------- o pagină ---------- */
function surseChip(ids) {
  const s = el('span', { className: 'pr-s' });
  for (const id of ids) {
    const x = SURSE[id];
    if (!x) continue;
    if (x.url) s.append(el('a', { href: x.url, target: '_blank', rel: 'noopener', textContent: id, title: x.titlu + (x.autor ? ' — ' + x.autor : '') }));
    else s.append(el('span', { className: x.curs ? 'curs' : '', textContent: id, title: x.titlu }));
  }
  return s;
}

/* preparatele reale ale unei pagini, cu autor și licență */
function figuri(id) {
  return (LAME?.pagini[id] || []).map(im => el('figure', { className: 'pr-fig' },
        el('img', { src: 'date/lame/' + im.fisier, alt: im.titlu, loading: 'lazy', className: 'pr-lama' }),
        el('figcaption', {},
          im.titlu + (im.coloratie ? ' — ' + im.coloratie : '') + '. ',
          im.observatii ? im.observatii + ' ' : '',
          im.modificari && !/^nici/i.test(im.modificari) ? 'Imaginea a fost ' + im.modificari + '. ' : (im.decupat || im.modificata) ? 'Imaginea a fost decupată. ' : '',
          el('a', { href: im.sursa, target: '_blank', rel: 'noopener', textContent: im.autor || 'sursa' }),
          im.citare ? ', ' + im.citare + ' ' : ' ',
          im.licenta_url ? el('a', { href: im.licenta_url, target: '_blank', rel: 'noopener', textContent: im.licenta }) : el('span', { textContent: im.licenta || '' }),
          /CC BY-SA/.test(im.licenta || '') && im.modificari ? el('span', { textContent: ' (versiunea modificată se redistribuie sub aceeași licență)' }) : null)));
}

async function arata(id) {
  await date();
  const c = PAG[id];
  if (!c) return;
  curent = id;
  if (deschis) lista($('pr-cauta')?.value || '');
  const d = DISC[id.split('/')[0]], P = $('pr-pag');
  P.hidden = false;
  if (mobil.matches) { $('pr-lista').hidden = true; $('panou').classList.remove('des'); $('fisa').hidden = true; }
  const lant = HARTA.lanturi.filter(l => l.lant.includes(id));
  const corp = [
    el('button', { type: 'button', className: 'pr-x', textContent: '×', ariaLabel: 'Închide pagina', onclick: () => ascunde() }),
    el('p', { className: 'pr-disc-n', textContent: d.nume }),
    el('h3', { textContent: c.titlu }),
    el('p', { className: 'pr-rez', textContent: c.rezumat }),
  ];
  corp[1].style.setProperty('--cul', d.cul); corp[3].style.setProperty('--cul', d.cul);
  if (c.ids?.length && !document.body.classList.contains('mic-on')) {
    const nume = c.structuri.join(', ');
    corp.push(el('div', { className: 'butoane' },
      bt('Arată în model', () => { const g = window.NeuroAtlas; g.arata(c.ids.filter(i => g.dupaId(i))); g.izoleaza(c.ids.filter(i => g.dupaId(i)), c.titlu); const n = c.ids.find(i => g.intreguri.get(i)); if (n) g.fisaIntreg(n); }),
      bt('Arată tot modelul', () => { window.NeuroAtlas.izoleaza(null); window.NeuroAtlas.readuTot(); })),
      el('p', { className: 'pr-mic', textContent: 'În model: ' + nume }));
  }
  corp.push(el('h4', { textContent: 'Ce se știe, cu sursa' }),
    el('ul', { className: 'pr-p' }, ...c.puncte.map(p => el('li', {}, p.text, surseChip(p.surse)))));
  const lame = figuri(id);
  if (lame.length) corp.push(el('h4', { textContent: lame.length > 1 ? 'Lame și preparate reale' : 'Lamă reală' }), ...lame);
  if (c.simulare || id === 'fiziologie/pa' || id === 'fiziologie/repaus' || id === 'histologie/neuron' || id === 'histologie/piramidal') {
    corp.push(el('h4', { textContent: 'Simulare și date măsurate' }), el('div', { id: 'pr-sim' }));
  }
  corp.push(el('h4', { textContent: 'Ce simplifică' }), el('ul', { className: 'pr-simpl' }, ...c.simplificari.map(s => el('li', { textContent: s }))));
  if (c.lipseste) corp.push(el('p', { className: 'pr-mic', textContent: 'Lipsește încă: ' + c.lipseste }));
  corp.push(el('h4', { textContent: 'Întrebări' }), ...c.intrebari.map(q => el('details', {}, el('summary', { textContent: q.i }), el('p', { textContent: q.r }))));
  if (lant.length) {
    corp.push(el('h4', { textContent: 'Aceeași temă, la alte discipline' }));
    for (const l of lant) {
      corp.push(el('p', { className: 'pr-mic', textContent: l.tema }));
      for (const alt of l.lant) {
        if (alt === id || !PAG[alt]) continue;
        const dd = DISC[alt.split('/')[0]], b = el('button', { type: 'button', className: 'pr-leg', onclick: () => dinText(alt) }, el('em', { textContent: dd.nume }), PAG[alt].titlu);
        corp.push(b);
      }
    }
  }
  P.replaceChildren(...corp);
  P.scrollTop = 0;
  if ($('pr-sim')) simulare(id, c.simulare, $('pr-sim'));
  if (!location.hash.startsWith('#p/' + id)) history.replaceState(history.state, '', '#p/' + id);
}
/* o legătură din text păstrează structura din care s-a pornit, dacă subiectul are ce arăta în ea */
function dinText(id) { const o = window.Microscop?.stare()?.opt, s = o?.structura && window.NeuroAtlas.dupaId(o.structura); intra(id, s && window.Microscop.pagini(s).includes(id) ? { structura: o.structura } : {}); }

/* ---------- drumul spre scenele 3D ---------- */
/* deschide scena subiectului; textul lui stă la un buton distanță, în „Citește” */
async function intra(id, opt = {}) {
  await date();
  const c = PAG[id]; if (!c) return;
  curent = id; ascunde();
  $('pr-lista').hidden = true; $('panou').classList.remove('des'); /* fișa închisă nu mai împinge modelul spre marginea de sus */ $('fisa').hidden = true; if (!window.Microscop.stare()) dispatchEvent(new Event('resize'));
  /* butonul Înapoi al telefonului iese din scenă, nu din site */
  const adr = '#p/' + id + (opt.structura ? '@' + opt.structura : ''); if (window.Microscop.stare() || history.state?.mic) history.replaceState({ mic: 1 }, '', adr); else history.pushState({ mic: 1 }, '', adr);
  await window.Microscop.deschide(id, c.titlu, c, opt);
}
async function citeste(id, laCalcul) {
  await arata(id); document.body.classList.add('mic-text');
  if (laCalcul) setTimeout(() => $('pr-sim')?.previousElementSibling.scrollIntoView({ block: 'start' }), 60);
}
function ascunde() { document.body.classList.remove('mic-text'); $('pr-pag').hidden = true; }
/* subiectele legate de o pagină și de structura atinsă, grupate pe discipline; cele mai apropiate sunt primele */
function lentile(id, structura, fir) {
  if (!PAG) return [];
  const s = structura && window.NeuroAtlas?.dupaId(structura), c = PAG[id], scor = new Map(), pune = (k, n) => scor.set(k, Math.max(scor.get(k) || 0, n));
  if (c && !s) pune(id, 1e3);
  /* seria pornită dintr-un subiect rămâne aceeași cât se trece de la o disciplină la alta */
  if (fir && PAG[fir] && fir !== id && !s) return lentile(fir).map(x => id.startsWith(x.d + '/') && !x.pagini.some(p => p.id === id) ? { ...x, pagini: [{ id, titlu: c.titlu }, ...x.pagini] } : x);
  /* din model se ajunge doar la paginile care au ce arăta în acel loc */
  if (s) window.Microscop?.pagini(s).filter(k => PAG[k]).forEach((k, i) => pune(k, 90 - i));
  if (c && s && !scor.has(id)) pune(id, 1);
  for (const l of HARTA.lanturi) if (id && !s && l.lant.includes(id)) l.lant.forEach(k => { if (PAG[k]) pune(k, 100); });
  if (c && !s) for (const x of Object.values(PAG)) { const n = x.ids?.filter(i => c.ids?.includes(i)).length; if (n) pune(x.id, 20 + n / x.ids.length * 10); }
  if (c && !s) for (const i of c.ids || []) { const o = window.NeuroAtlas?.dupaId(i); if (o) pentruStructura(o).forEach((x, k) => pune(x.id, 15 - k * .1)); }
  return Object.entries(DISC).map(([d, m]) => ({ d, nume: m.nume, cul: m.cul, pagini: [...scor].filter(([k]) => k.startsWith(d + '/')).sort((a, b) => b[1] - a[1]).slice(0, s ? 12 : 6).map(([k]) => ({ id: k, titlu: PAG[k].titlu })) }));
}

/* ---------- grafic cu linii, cu cursor și tabel ---------- */
function grafic(parinte, { serii, xlab, ylab, titlu, inalt = 150, xfix = 0, yfix = 0, zero = false, note }) {
  const fig = el('figure', { className: 'pr-fig' });
  if (serii.length > 1) fig.append(el('div', { className: 'pr-leg-g' }, ...serii.map((s, i) => { const sp = el('span', {}, el('b'), s.nume); sp.firstChild.style.setProperty('--cul', s.cul || CULORI[i % 3]); return sp; })));
  const cv = el('canvas', { height: inalt });
  fig.append(cv);
  if (titlu || note) fig.append(el('figcaption', {}, titlu || '', note ? el('span', { textContent: (titlu ? ' ' : '') + note }) : null));
  parinte.append(fig);
  const xs = serii.flatMap(s => s.x), ys = serii.flatMap(s => s.y);
  let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  if (zero) { y0 = Math.min(0, y0); y1 = Math.max(0, y1); }
  const m = (y1 - y0) * 0.08 || 1; y0 -= m; y1 += m;
  const L = 46, Rp = 10, T = 8, B = 26;
  let W = 0, H = inalt;
  const px = (x) => L + ((x - x0) / (x1 - x0 || 1)) * (W - L - Rp);
  const py = (y) => H - B - ((y - y0) / (y1 - y0 || 1)) * (H - T - B);
  const fmt = (v, n) => v.toFixed(n).replace('.', ',').replace(/,0+$/, '');
  function deseneaza(cx = null) {
    const dpr = Math.min(devicePixelRatio || 1, 2);
    W = cv.clientWidth || 300;
    cv.width = W * dpr; cv.height = H * dpr;
    const g = cv.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.clearRect(0, 0, W, H);
    g.font = '11px "JetBrains Mono",monospace'; g.textBaseline = 'middle';
    g.strokeStyle = '#17333f'; g.lineWidth = 1; g.fillStyle = '#93a0b8';
    for (let i = 0; i <= 4; i++) { /* grilă discretă */
      const y = T + (i * (H - T - B)) / 4, v = y1 - (i * (y1 - y0)) / 4;
      g.beginPath(); g.moveTo(L, y); g.lineTo(W - Rp, y); g.stroke();
      g.textAlign = 'right'; g.fillText(fmt(v, yfix), L - 6, y);
    }
    g.textAlign = 'center';
    for (let i = 0; i <= 3; i++) { const v = x0 + (i * (x1 - x0)) / 3; g.fillText(fmt(v, xfix), px(v), H - B + 11); }
    g.fillText(xlab, (L + W - Rp) / 2, H - 4);
    g.save(); g.translate(11, (T + H - B) / 2); g.rotate(-Math.PI / 2); g.fillText(ylab, 0, 0); g.restore();
    g.lineWidth = 2; g.lineJoin = 'round';
    serii.forEach((s, i) => {
      g.strokeStyle = s.cul || CULORI[i % 3];
      g.beginPath();
      for (let k = 0; k < s.x.length; k++) { const X = px(s.x[k]), Y = py(s.y[k]); k ? g.lineTo(X, Y) : g.moveTo(X, Y); }
      g.stroke();
    });
    if (cx != null && cx >= L && cx <= W - Rp) {
      g.strokeStyle = '#3d5568'; g.lineWidth = 1;
      g.beginPath(); g.moveTo(cx, T); g.lineTo(cx, H - B); g.stroke();
      const xv = x0 + ((cx - L) / (W - L - Rp)) * (x1 - x0);
      const linii = serii.map((s, i) => {
        let k = 0; while (k < s.x.length - 1 && s.x[k + 1] < xv) k++;
        g.fillStyle = s.cul || CULORI[i % 3];
        g.beginPath(); g.arc(px(s.x[k]), py(s.y[k]), 4, 0, 7); g.fill();
        g.strokeStyle = '#070a12'; g.lineWidth = 2; g.stroke();
        return (serii.length > 1 ? s.nume + ': ' : '') + fmt(s.y[k], Math.max(yfix, 1));
      });
      sfat(cv, cx, fmt(xv, Math.max(xfix, 1)) + ' ' + xlab.split(' ')[0] + '\n' + linii.join('\n'));
    } else sfat(null);
  }
  cv.addEventListener('pointermove', e => deseneaza(e.offsetX));
  cv.addEventListener('pointerleave', () => deseneaza());
  new ResizeObserver(() => deseneaza()).observe(cv);
  deseneaza();
  /* tabel, pentru cine nu poate citi graficul */
  const t = bt('Tabel', () => {
    const vechi = fig.querySelector('table');
    if (vechi) { vechi.remove(); t.setAttribute('aria-expanded', 'false'); return; }
    t.setAttribute('aria-expanded', 'true');
    const pas = Math.max(1, Math.floor(serii[0].x.length / 12));
    const tab = el('table', { className: 'pr-tab' }, el('tr', {}, el('th', { textContent: xlab }), ...serii.map(s => el('th', { textContent: s.nume }))));
    for (let k = 0; k < serii[0].x.length; k += pas) tab.append(el('tr', {}, el('td', { textContent: fmt(serii[0].x[k], Math.max(xfix, 1)) }), ...serii.map(s => el('td', { textContent: fmt(s.y[k] ?? NaN, Math.max(yfix, 1)) }))));
    fig.append(tab);
  });
  t.setAttribute('aria-expanded', 'false');
  fig.append(el('div', { className: 'butoane' }, t));
  return { fig, redeseneaza: () => deseneaza() };
}

function sfat(cv, x, text) {
  let s = $('pr-sfat');
  if (!cv) { s?.remove(); return; }
  if (!s) { s = el('div', { id: 'pr-sfat', className: 'pr-sfat' }); document.body.append(s); }
  const r = cv.getBoundingClientRect();
  s.textContent = text;
  s.style.left = Math.min(r.left + x + 12, innerWidth - 150) + 'px';
  s.style.top = r.top + 8 + 'px';
}

function bare(parinte, { date, ylab, titlu, cul = CULORI[0], max }) {
  const fig = el('figure', { className: 'pr-fig' }), cv = el('canvas', { height: 20 + date.length * 26 });
  fig.append(cv, el('figcaption', { textContent: titlu }));
  parinte.append(fig);
  const M = max ?? Math.max(...date.map(d => d.v)) * 1.05;
  function deseneaza(hv = -1) {
    const dpr = Math.min(devicePixelRatio || 1, 2), W = cv.clientWidth || 300, H = cv.height / dpr || cv.clientHeight;
    cv.width = W * dpr; cv.height = (20 + date.length * 26) * dpr;
    const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.font = '12px "IBM Plex Sans",system-ui,sans-serif'; g.textBaseline = 'middle';
    const L = Math.min(Math.max(...date.map(d => g.measureText(d.nume).width)) + 12, W * .55);
    date.forEach((d, i) => {
      const y = 14 + i * 26, w = Math.max(2, ((d.v / M) * (W - L - 54)));
      g.fillStyle = '#93a0b8'; g.textAlign = 'right'; g.fillText(d.nume, L - 8, y);
      g.fillStyle = i === hv ? '#c3aaff' : cul;
      g.beginPath(); g.roundRect(L, y - 7, w, 14, [0, 4, 4, 0]); g.fill();
      g.fillStyle = '#eef1f8'; g.textAlign = 'left'; g.fillText(d.et ?? String(d.v).replace('.', ','), L + w + 7, y);
    });
    if (hv >= 0 && date[hv].nota) sfat(cv, L + 20, date[hv].nota); else sfat(null);
  }
  cv.addEventListener('pointermove', e => deseneaza(Math.floor((e.offsetY - 1) / 26)));
  cv.addEventListener('pointerleave', () => deseneaza());
  new ResizeObserver(() => deseneaza()).observe(cv);
  deseneaza();
  fig.append(el('table', { className: 'pr-tab' }, el('tr', {}, el('th', { textContent: 'Substanță' }), el('th', { textContent: ylab })),
    ...date.map(d => el('tr', {}, el('td', { textContent: d.nume }), el('td', { textContent: (d.et ?? d.v) + (d.nota ? ' — ' + d.nota : '') })))));
  return fig;
}

/* ---------- comenzi ---------- */
function comanda(parinte, { eticheta, min, max, pas, val, unit = '', la }) {
  const out = el('output', { textContent: String(val).replace('.', ',') + unit });
  const inp = el('input', { type: 'range', min, max, step: pas, value: val });
  inp.oninput = () => { out.textContent = String(+inp.value).replace('.', ',') + unit; la(+inp.value); };
  parinte.append(el('label', {}, el('span', { textContent: eticheta }), out, inp));
  return inp;
}
const alege = (parinte, optiuni, val, la) => {
  const s = el('div', { className: 'seg', role: 'group' }, ...optiuni.map(o => {
    const b = bt(o.n, () => { [...s.children].forEach(x => x.setAttribute('aria-pressed', String(x === b))); la(o.v); });
    b.setAttribute('aria-pressed', String(o.v === val));
    return b;
  }));
  parinte.append(s); return s;
};

/* numele substanțelor din Guide to Pharmacology și cuvintele din Allen Cell Types, în română */
const SUBST = { '5-hydroxytryptamine': 'serotonină', clozapine: 'clozapină', aripiprazole: 'aripiprazol', buspirone: 'buspironă', quetiapine: 'quetiapină', ketanserin: 'ketanserină', olanzapine: 'olanzapină', chlorpromazine: 'clorpromazină', risperidone: 'risperidonă', galantamine: 'galantamină', rivastigmine: 'rivastigmină', '(-)-noradrenaline': 'noradrenalină', amitriptyline: 'amitriptilină', prazosin: 'prazosină', clonidine: 'clonidină', adenosine: 'adenozină', caffeine: 'cafeină', theophylline: 'teofilină', istradefylline: 'istradefilină', isoprenaline: 'isoprenalină', metoprolol: 'metoprolol', bupropion: 'bupropionă', methylphenidate: 'metilfenidat', dopamine: 'dopamină', ropinirole: 'ropinirol', pramipexole: 'pramipexol', amisulpride: 'amisulpridă', sulpiride: 'sulpiridă', histamine: 'histamină', diphenhydramine: 'difenhidramină', acetylcholine: 'acetilcolină', atropine: 'atropină', pirenzepine: 'pirenzepină', scopolamine: 'scopolamină', trihexyphenidyl: 'trihexifenidil', oxybutynin: 'oxibutinină', methadone: 'metadonă', fentanyl: 'fentanil', morphine: 'morfină', buprenorphine: 'buprenorfină', naloxone: 'naloxonă', duloxetine: 'duloxetină', imipramine: 'imipramină', reboxetine: 'reboxetină', venlafaxine: 'venlafaxină', fluoxetine: 'fluoxetină', paroxetine: 'paroxetină', sertraline: 'sertralină' };
const ACT = { Agonist: 'agonist', 'Full agonist': 'agonist', 'Partial agonist': 'agonist parțial', Antagonist: 'antagonist', 'Inverse agonist': 'agonist invers', Inhibition: 'inhibitor', Inhibitor: 'inhibitor', Positive: 'modulator alosteric pozitiv' };
const ARII = { 'middle temporal gyrus': 'girusul temporal mijlociu', 'inferior frontal gyrus': 'girusul frontal inferior' }, OPER = { epilepsy: 'epilepsie', tumor: 'tumoră' };

/* ---------- simulările ---------- */
function simulare(id, tip, gazda) {
  const cmd = el('div', { className: 'pr-cmd' }), plot = el('div');
  gazda.replaceChildren(cmd, plot);
  const sub = (txt) => gazda.append(el('p', { className: 'pr-mic', textContent: txt }));

  if (tip === 'hh') {
    let T = 18.5, bloc = 0;
    const randeaza = () => {
      const r = simulatePatch({ T, naBlock: bloc, tMax: 20, stim: (t) => (t >= 1 && t < 1.5 ? 20 : 0) });
      plot.replaceChildren();
      grafic(plot, { serii: [{ nume: 'Potențial', x: r.t, y: r.v.map(v => v - 65) }], xlab: 'ms', ylab: 'mV', yfix: 0, xfix: 0, titlu: 'Potențialul de acțiune calculat din ecuațiile Hodgkin-Huxley (1952), la ' + String(T).replace('.', ',') + ' °C.' });
      grafic(plot, { serii: [{ nume: 'm (Na activare)', x: r.t, y: r.m }, { nume: 'h (Na inactivare)', x: r.t, y: r.h }, { nume: 'n (K)', x: r.t, y: r.n }], xlab: 'ms', ylab: 'fracție', yfix: 1, titlu: 'Porțile canalelor. Sodiul se deschide repede și se inactivează; potasiul se deschide lent.' });
      const v = simulateAxon({ T, naBlock: bloc }).velocity;
      plot.append(el('p', { className: 'pr-val' }, 'Viteza de conducere: ', el('b', { textContent: v.toFixed(2).replace('.', ',') + ' m/s' }),
        T === 18.5 && !bloc ? ' (Hodgkin și Huxley au calculat 18,8 m/s la 18,5 °C)' : ''));
    };
    comanda(cmd, { eticheta: 'Temperatura', min: 6, max: 25, pas: .5, val: 18.5, unit: ' °C', la: v => { T = v; randeaza(); } });
    comanda(cmd, { eticheta: 'Canale de sodiu blocate', min: 0, max: 95, pas: 5, val: 0, unit: ' %', la: v => { bloc = v / 100; randeaza(); } });
    randeaza();
    sub('Axon gigant de calmar, nemielinizat, diametru 476 µm. Ecuațiile sunt cele originale, cu repausul la zero; graficul le mută la −65 mV, convenția de azi.');
    allenPanou(gazda, '508421103');
  }

  if (tip === 'ghk') {
    let ko = 4, p = 0.04;
    const inn = { K: 140, Na: 12, Cl: 10 }, randeaza = () => {
      const out = { K: ko, Na: 145, Cl: 116 };
      const x = [], ek = [], vm = [];
      for (let k = 1; k <= 20; k += 0.25) { x.push(k); ek.push(nernst(1, k, inn.K)); vm.push(ghk({ P: { K: 1, Na: p, Cl: 0.45 }, out: { ...out, K: k }, inn })); }
      plot.replaceChildren();
      grafic(plot, { serii: [{ nume: 'Nernst, potasiu', x, y: ek }, { nume: 'Goldman, membrana reală', x, y: vm }], xlab: 'K⁺ extracelular (mM)', ylab: 'mV', titlu: 'Potențialul de repaus urmează potasiul, dar nu îl atinge, pentru că membrana lasă și sodiu să intre.' });
      plot.append(el('p', { className: 'pr-val' },
        'E(K⁺): ', el('b', { textContent: nernst(1, ko, inn.K).toFixed(1).replace('.', ',') + ' mV' }),
        'E(Na⁺): ', el('b', { textContent: nernst(1, 145, inn.Na).toFixed(1).replace('.', ',') + ' mV' }),
        'Repaus: ', el('b', { textContent: ghk({ P: { K: 1, Na: p, Cl: 0.45 }, out, inn }).toFixed(1).replace('.', ',') + ' mV' })));
    };
    comanda(cmd, { eticheta: 'Potasiu extracelular', min: 1, max: 20, pas: .5, val: 4, unit: ' mM', la: v => { ko = v; randeaza(); } });
    comanda(cmd, { eticheta: 'Permeabilitatea pentru sodiu', min: 1, max: 20, pas: 1, val: 4, unit: ' % din cea pentru K⁺', la: v => { p = v / 100; randeaza(); } });
    randeaza();
    sub('Concentrații intracelulare: K⁺ 140 mM, Na⁺ 12 mM, Cl⁻ 10 mM, la 37 °C. Permeabilitățile sunt raportate la cea pentru potasiu.');
    allenPanou(gazda, '508421103');
  }

  if (tip === 'synapse') {
    let rec = 'AMPA', mg = 1, v = -65, re = 1;
    const randeaza = () => {
      const r = simulateSynapse({ receptor: rec, spikes: [5], mg, v, reuptake: re, tMax: rec === 'NMDA' ? 400 : 120 });
      plot.replaceChildren();
      grafic(plot, { serii: [{ nume: 'Receptori deschiși', x: r.t, y: r.open }], xlab: 'ms', ylab: 'fracție', yfix: 2, titlu: 'Cinetica receptorului ' + rec + ', după Destexhe, Mainen și Sejnowski (1998).' });
      grafic(plot, { serii: [{ nume: 'Curent', x: r.t, y: r.current, cul: CULORI[1] }], xlab: 'ms', ylab: 'nA (relativ)', yfix: 2, zero: true, titlu: 'Curentul depinde și de forța motrice, deci de potențialul membranei.' });
      if (rec === 'NMDA') {
        const vv = [], f = [];
        for (let k = -90; k <= 40; k += 2) { vv.push(k); f.push(1 / (1 + Math.exp(-0.062 * k) * (mg / 3.57))); }
        grafic(plot, { serii: [{ nume: 'Canal liber de Mg²⁺', x: vv, y: f, cul: CULORI[2] }], xlab: 'mV', ylab: 'fracție', yfix: 2, titlu: 'Blocul de magneziu (Jahr și Stevens, 1990): canalul se eliberează doar când celula este deja depolarizată.' });
      }
    };
    alege(cmd, [{ n: 'AMPA', v: 'AMPA' }, { n: 'NMDA', v: 'NMDA' }, { n: 'GABA-A', v: 'GABAA' }], rec, x => { rec = x; randeaza(); });
    comanda(cmd, { eticheta: 'Potențialul membranei', min: -90, max: 40, pas: 5, val: -65, unit: ' mV', la: x => { v = x; randeaza(); } });
    comanda(cmd, { eticheta: 'Magneziu extracelular', min: 0, max: 3, pas: .1, val: 1, unit: ' mM', la: x => { mg = x; randeaza(); } });
    comanda(cmd, { eticheta: 'Recaptare', min: 20, max: 100, pas: 10, val: 100, unit: ' %', la: x => { re = x / 100; randeaza(); } });
    randeaza();
    sub('Un singur impuls presinaptic, transmițător 1 mM timp de 1 ms. Modelul are două stări, deci nu arată desensibilizarea.');
  }

  if (tip === 'dose') {
    const tinte = Object.keys(FARMA.date), numeTinta = t => t.replace(' (Yt blood group)', '').replace(/^GABAA receptor (α\d) subunit$/, 'GABA-A, subunitatea $1').replace(/ receptor$/, '').replace('-adrenoceptor', '').replace('butyrylcholinesterase', 'butirilcolinesterază').replace('acetylcholinesterase', 'acetilcolinesterază');
    const prefer = { 'farmacologie/opioide': 'μ receptor', 'farmacologie/colinergic': 'M2 receptor', 'farmacologie/antipsihotice': 'D2 receptor', 'farmacologie/antidepresive': 'SERT', 'farmacologie/antiparkinsoniene': 'D2 receptor', 'farmacologie/adrenergic': 'β1-adrenoceptor', 'farmacologie/dopaminergic': 'D2 receptor', 'farmacologie/serotoninergic': '5-HT2A receptor', 'farmacologie/antialzheimer': 'acetylcholinesterase (Yt blood group)', 'farmacologie/benzodiazepine': 'GABAA receptor α1 subunit', 'farmacologie/excitante': 'A2A receptor' };
    let tinta = prefer[id] && tinte.includes(prefer[id]) ? prefer[id] : tinte[0], antag = 0;
    const randeaza = () => {
      const d = FARMA.date[tinta];
      const intrari = Object.entries(d).map(([lig, u]) => { const k = u.pKi || u.pKd || u.pIC50 || u.pEC50; const t = u.pKi ? 'pKi' : u.pKd ? 'pKd' : u.pIC50 ? 'pIC50' : 'pEC50'; const blocheaza = /Antagonist/.test(k.tip) || lig === 'flumazenil'; return { lig: SUBST[lig] || lig, p: k.val, blocheaza, partial: /Partial/.test(k.actiune), act: lig === 'flumazenil' ? 'antagonist pe situl benzodiazepinelor' : ACT[k.actiune] || ACT[k.tip], unit: t, pmid: k.pmid, lo: k.lo, hi: k.hi }; }).sort((a, b) => b.p - a.p);
      plot.replaceChildren();
      bare(plot, {
        date: intrari.map(x => ({ nume: x.lig, v: x.p, et: x.unit + ' ' + x.p.toFixed(2).replace('.', ','), nota: x.act + (x.lo && x.hi ? `\nintervalul raportat: ${x.lo}–${x.hi}`.replaceAll('.', ',') : '') + (x.pmid ? '\nPubMed ' + x.pmid : '') })),
        ylab: 'Afinitate (p, mai mare = mai puternic)', titlu: 'Afinități măsurate pe ținta umană ' + numeTinta(tinta) + ', din Guide to Pharmacology 2026.4.',
      });
      const agon = intrari.find(x => !x.blocheaza && !x.partial) || intrari.find(x => !x.blocheaza) || intrari[0];
      const ec50 = pToM(agon.p), x = [], y = [], y2 = [];
      for (let lg = -11; lg <= -3; lg += 0.1) { const A = 10 ** lg; x.push(lg); y.push(hill(A, ec50) * 100); y2.push(competitive(A, ec50, antag * 1e-9, pToM((intrari.find(z => z.blocheaza) || agon).p)) * 100); }
      const anta = intrari.find(z => z.blocheaza);
      grafic(plot, {
        serii: [{ nume: agon.lig, x, y }, ...(anta && antag ? [{ nume: '+ ' + anta.lig + ' ' + antag + ' nM', x, y: y2 }] : [])],
        xlab: 'log concentrație (M)', ylab: '% din efectul maxim', yfix: 0, titlu: 'Curba Hill cu n = 1, pornind de la afinitatea măsurată. Antagonistul competitiv mută curba la dreapta, fără să scadă maximul.',
      });
      if (anta) plot.append(el('p', { className: 'pr-mic', textContent: 'Raportul de doze (Gaddum-Schild) la ' + antag + ' nM ' + anta.lig + ': ' + (1 + (antag * 1e-9) / pToM(anta.p)).toFixed(2).replace('.', ',') }));
    };
    const sel = el('select', { className: 'pr-sel', ariaLabel: 'Ținta moleculară' },
      ...tinte.sort().map(t => el('option', { value: t, selected: t === tinta, textContent: numeTinta(t) })));
    sel.onchange = () => { tinta = sel.value; randeaza(); };
    cmd.append(el('label', {}, el('span', { textContent: 'Ținta moleculară' }), el('output'), sel));
    comanda(cmd, { eticheta: 'Antagonist competitiv', min: 0, max: 100, pas: 5, val: 0, unit: ' nM', la: v => { antag = v; randeaza(); } });
    randeaza();
    sub('Valorile sunt mediana rapoartelor din Guide to Pharmacology, pe receptori umani. Curba este calculată, nu măsurată: presupune un singur sit și efect proporțional cu ocuparea.');
  }

  if (tip === 'basalGanglia') {
    let da = 1, dbs = 0;
    const randeaza = () => {
      const r = basalGanglia({ da, stnDbs: dbs });
      plot.replaceChildren();
      bare(plot, { date: [['Striat, calea directă (D1)', r.D1], ['Striat, calea indirectă (D2)', r.D2], ['Globus pallidus extern', r.GPe], ['Nucleu subtalamic', r.STN], ['Globus pallidus intern', r.GPi], ['Talamus', r.Th]].map(([n, v]) => ({ nume: n, v: +v.toFixed(2), et: v.toFixed(2).replace('.', ',') })), ylab: 'Activitate (relativă)', titlu: 'Activitatea nucleilor, model de rată după schema Albin-DeLong. Dopamină ' + Math.round(da * 100) + ' %.', max: 3 });
      plot.append(el('p', { className: 'pr-val' }, 'Talamusul ajunge la ', el('b', { textContent: Math.round(r.Th * 100) + ' %' }), ' din activitatea normală.'));
    };
    comanda(cmd, { eticheta: 'Dopamină în striat', min: 0, max: 100, pas: 5, val: 100, unit: ' %', la: v => { da = v / 100; randeaza(); } });
    comanda(cmd, { eticheta: 'Stimulare profundă a nucleului subtalamic', min: 0, max: 100, pas: 10, val: 0, unit: ' % blocat', la: v => { dbs = v / 100; randeaza(); } });
    randeaza();
    sub('Model didactic: contează direcția schimbărilor, nu valorile absolute. Ponderile sunt alese, nu măsurate, și nu există aici calea hiperdirectă.');
  }

  if (tip === 'ionizare') {
    const anestezice = [['Lidocaină', 7.7], ['Bupivacaină', 8.1], ['Procaină', 8.9], ['Mepivacaină', 7.6], ['Ropivacaină', 8.1]];
    let pH = 7.4;
    const randeaza = () => {
      plot.replaceChildren();
      bare(plot, { date: anestezice.map(([n, k]) => { const f = unionizedBase(k, pH) * 100; return { nume: n + ' (pKa ' + String(k).replace('.', ',') + ')', v: +f.toFixed(1), et: f.toFixed(1).replace('.', ',') + ' %' }; }), ylab: 'Fracția neionizată', titlu: 'Fracția care traversează membrana, la pH ' + String(pH).replace('.', ',') + ', din ecuația Henderson-Hasselbalch.', max: 100 });
      const x = [], y = [], y2 = [];
      for (let p = 5.5; p <= 8.5; p += 0.05) { x.push(p); y.push(unionizedBase(7.7, p) * 100); y2.push(unionizedBase(8.1, p) * 100); }
      grafic(plot, { serii: [{ nume: 'Lidocaină', x, y }, { nume: 'Bupivacaină', x, y: y2 }], xlab: 'pH-ul țesutului', ylab: '% neionizat', yfix: 0, xfix: 1, titlu: 'În țesutul inflamat, acid, scade partea care poate intra în nerv. De aceea anestezia prinde greu într-un abces.' });
    };
    comanda(cmd, { eticheta: 'pH-ul țesutului', min: 5.5, max: 8, pas: .1, val: 7.4, la: v => { pH = v; randeaza(); } });
    randeaza();
    sub('Valorile pKa sunt cele folosite la curs și în literatura de anestezie. Ecuația descrie doar echilibrul acido-bazic, nu și legarea de proteine sau difuzia prin teacă.');
  }

  if (!tip) allenPanou(gazda, id === 'histologie/piramidal' || id === 'histologie/neuron' ? '541545716' : '508421103');
}

/* ---------- înregistrări reale, Allen Cell Types ---------- */
async function allenPanou(gazda, specimen) {
  const box = el('div');
  gazda.append(box);
  const d = await allen(specimen);
  const c = d.caracteristici_allen, repaus = c.repaus_mV, corectat = repaus - 14;
  const ro = { hiperpolarizant: 'curent hiperpolarizant', sub_prag: 'sub prag', prag_reobaza: 'la reobază', peste_prag: 'peste prag' };
  const serii = d.inregistrari.map((r, i) => ({ nume: ro[r.rol] + ' (' + r.curent_pA + ' pA)', x: r.t_ms, y: r.V_mV, cul: CULORI[i % 3] }));
  box.replaceChildren(el('h4', { textContent: 'Înregistrare reală, neuron uman' }));
  grafic(box, { serii: [serii[3]], xlab: 'ms', ylab: 'mV', titlu: d.nume ? d.tip + ', ' + (ARII[d.arie.nume] || d.arie.nume) + ', stratul ' + d.arie.strat + '. Treapta de curent de ' + d.inregistrari[3].curent_pA + ' pA, 1 s.' : '', inalt: 170 });
  grafic(box, { serii: serii.slice(0, 3), xlab: 'ms', ylab: 'mV', titlu: 'Aceeași celulă, la curenți mai mici. La reobază apare primul potențial de acțiune.', inalt: 170 });
  const fi = d.curba_f_I.filter(p => p.curent_pA >= 0);
  grafic(box, { serii: [{ nume: 'Potențiale în 1 s', x: fi.map(p => p.curent_pA), y: fi.map(p => p.nr_potentiale), cul: CULORI[1] }], xlab: 'curent injectat (pA)', ylab: 'potențiale/s', yfix: 0, titlu: 'Curba f-I: cu cât curentul este mai mare, cu atât celula descarcă mai des. Intensitatea stimulului devine frecvență.' });
  box.append(el('p', { className: 'pr-val' },
    'Repaus: ', el('b', { textContent: repaus.toFixed(1).replace('.', ',') + ' mV' }),
    'corectat: ', el('b', { textContent: corectat.toFixed(1).replace('.', ',') + ' mV' }),
    'Prag: ', el('b', { textContent: c.prag_mV.toFixed(1).replace('.', ',') + ' mV' }),
    'Rezistență: ', el('b', { textContent: Math.round(c.rezistenta_intrare_MOhm) + ' MΩ' }),
    'τ: ', el('b', { textContent: c.tau_ms.toFixed(1).replace('.', ',') + ' ms' }),
    'Reobază: ', el('b', { textContent: c.reobaza_pA + ' pA' })),
    el('p', { className: 'pr-mic' }, 'Donator: ' + d.donator.varsta.replace('yrs', 'de ani') + ', ' + (d.donator.sex === 'Male' ? 'bărbat' : 'femeie') + ', țesut îndepărtat chirurgical (' + (OPER[d.donator.context_chirurgical] || d.donator.context_chirurgical) + '). Valorile nu sunt corectate pentru potențialul de joncțiune lichidă de −14 mV; corecția este arătată alături. ',
      el('a', { href: d.sursa, target: '_blank', rel: 'noopener', textContent: 'Allen Cell Types Database' })));
}

/* ---------- legătura cu modelul 3D ---------- */
/* paginile unei structuri: întâi cele care vorbesc numai despre ea, apoi cele despre întregul din care face parte */
function pentruStructura(s) {
  if (!PAG || !s) return [];
  const N = window.NeuroAtlas, larg = i => i === s.id ? 0 : s.parti?.some(x => x.id === i) ? 1 : N.intreguri.get(i)?.set?.has(s.id) ? N.intreguri.get(i).set.size : 1e9;
  return Object.values(PAG).map(c => [Math.min(...(c.ids || []).map(larg)), c.ids?.length || 0, c]).filter(x => x[0] < 1e9).sort((a, b) => a[0] - b[0] || a[1] - b[1]).map(x => x[2]);
}
const coboara = (s, d) => { const L = lentile(null, s.id), x = (d && L.find(y => y.d === d)) || L.find(y => y.pagini.length); if (x?.pagini.length) intra(x.pagini[0].id, { structura: s.id }); };
/* în fișa unei structuri: cele cinci lentile prin care se poate coborî în ea */
function inFisa() {
  const s = window.NeuroAtlas?.stare?.sel, f = $('fisa');
  if (!s || f.hidden || $('pr-in-fisa') || !PAG) return;
  const L = lentile(null, s.id); if (!L.some(x => x.pagini.length)) return;
  const d = el('div', { id: 'pr-in-fisa' }, el('p', { textContent: 'Coboară în structură' }), el('div', { className: 'pr-lentile' }, ...L.map(x => { const b = bt(x.nume, () => coboara(s, x.d)); b.style.setProperty('--cul', x.cul); if (x.pagini.length) b.title = x.pagini[0].titlu; else { b.disabled = true; b.title = 'Fără un subiect pentru acest loc'; } return b; })));
  (f.querySelector('.la') || f.querySelector('h2')).after(d);
}
/* zoomul din atlas nu se oprește la suprafață: cine continuă să apropie intră în țesut */
function pragul() {
  const { ctl, cam, sub } = window.NeuroAtlas._, cv = $('scena'), P = new Map(); let suma = 0, d0 = 0, xy = null;
  const aproape = () => cam.position.distanceTo(ctl.target) < 13, liber = () => !document.body.classList.contains('mic-on');
  const pil = el('button', { type: 'button', id: 'pr-prag', hidden: true }); document.body.append(pil); let tinta = null;
  const gaseste = () => { const s = window.NeuroAtlas.stare.sel || (xy ? sub(...xy) : sub(innerWidth / 2, innerHeight / 2)); return s && window.Microscop?.pagini(s).length ? s : null; };
  const intraAici = () => { const s = gaseste() || tinta; suma = 0; if (s && liber()) coboara(s); };
  cv.addEventListener('wheel', e => { xy = [e.clientX, e.clientY]; if (e.deltaY < 0 && aproape()) { suma += Math.min(120, -e.deltaY); if (suma > 420) intraAici(); } else suma = 0; }, { passive: true });
  cv.addEventListener('pointerdown', e => { P.set(e.pointerId, [e.clientX, e.clientY]); d0 = 0; });
  cv.addEventListener('pointermove', e => { if (!P.has(e.pointerId)) return; P.set(e.pointerId, [e.clientX, e.clientY]); if (P.size !== 2) return; const [a, b] = [...P.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]); xy = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]; if (!aproape()) { d0 = 0; return; } d0 ||= d; if (d > d0 * 1.45) { P.clear(); d0 = 0; intraAici(); } });
  for (const x of ['pointerup', 'pointercancel', 'pointerleave']) cv.addEventListener(x, e => { P.delete(e.pointerId); d0 = 0; });
  let ceas = 0; ctl.addEventListener('change', () => { if (ceas) return; ceas = setTimeout(() => { ceas = 0; const s = liber() && cam.position.distanceTo(ctl.target) < 45 && $('fisa').hidden ? gaseste() : null; tinta = s; pil.hidden = !s; if (s) pil.textContent = 'Coboară în ' + s.ro; }, 220); });
  pil.onclick = () => { if (tinta) coboara(tinta); pil.hidden = true; };
}
function urmareste() { date().then(() => { inFisa(); new MutationObserver(inFisa).observe($('fisa'), { childList: true, attributes: true, attributeFilter: ['hidden'] }); pragul(); }); }

/* ---------- pornire ---------- */
construieste();
const dinAdresa = h => { const [id, st] = h.slice(2).split('@'); return intra(id, st ? { structura: st } : {}); };
addEventListener('hashchange', () => { const h = decodeURIComponent(location.hash.slice(1)); if (h.startsWith('p/')) dinAdresa(h); else if (window.Microscop?.stare()) window.Microscop.inchide(); });
const start = decodeURIComponent(location.hash.slice(1));
addEventListener('mic-inchis', () => { ascunde(); curent = null; if (history.state?.mic) history.back(); else if (location.hash.startsWith('#p/')) history.replaceState(null, '', location.pathname + location.search); if (deschis) { $('pr-lista').hidden = false; lista(); } else if (window.NeuroAtlas.stare.sel) { $('fisa').hidden = false; dispatchEvent(new Event('resize')); } });
const porneste = async () => { urmareste(); if (start.startsWith('p/')) { while (!window.NeuroAtlas._.gata()) await new Promise(r => setTimeout(r, 120)); history.replaceState(null, '', location.pathname + location.search); dinAdresa(start); } };
/* pe un telefon lent modelul poate porni după pagină, deci așteptăm chiar modelul */
const asteapta = () => window.NeuroAtlas?._ ? porneste() : setTimeout(asteapta, 100); asteapta();
window.NeuroAtlasPerspective = { arata, intra, citeste, ascunde, lentile, lame: figuri, comuta, pentruStructura, date };
