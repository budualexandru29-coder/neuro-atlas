import * as THREE from 'three';
import {OrbitControls} from '../vendor/OrbitControls.js';

const $ = i => document.getElementById(i);
const el = (t, p = {}, ...c) => { const e = Object.assign(document.createElement(t), p); e.append(...c); return e; };
const norm = s => s.normalize('NFD').replace(/[\u0300-\u036f]/g, '').toLowerCase();

/* ---------- organizarea atlasului ---------- */
/* Întregurile (Encefal > Cerebel > Emisfera stângă…) vin din data/atlas.json: meta.arbore, iar câmpul `in` al fiecărei structuri spune din care face parte. */
const NOD = new Map(), RADACINI = [], GR = {};
function organizeaza() {
  META.arbore.forEach(n => { n.copii = []; n.ale = []; n.toate = []; NOD.set(n.id, n); }); META.arbore.forEach(n => (n.p ? NOD.get(n.p).copii : RADACINI).push(n));
  LISTA.forEach(s => { (GR[s.g] ??= []).push(s); let n = NOD.get(s.in); n.ale.push(s); if (!s.asc) for (; n; n = NOD.get(n.p)) n.toate.push(s); });
  for (const [g, id] of Object.entries(INTREG)) for (const p of 'sd') { const t = S.get(id + '-' + p); t.parti = GR[g].filter(s => s !== t && s.s === p && !s.asc); t.parti.forEach(s => s.tot = t); }
  NOD.forEach(n => n.set = new Set(n.toate.map(s => s.id)));
  for (const [k, [ro, la, c, cuv, note, x = {}]] of Object.entries(ANSAMBLU)) {
    const n = NOD.get(k), toate = n.toate.filter(s => !x.g || x.g.includes(s.g)), id = x.id || la.toLowerCase().replace(/[^a-z]+/g, '-'), W = [];
    for (const p of x.unul ? [''] : ['s', 'd']) {
      const parti = p ? toate.filter(s => s.s === p) : toate, f = parti.find(s => x.fata ? x.fata.test(s.id) : !x.ad?.includes(s.g)), lo = [0, 1, 2].map(i => Math.min(...parti.map(s => s.b[i]))), hi = [0, 1, 2].map(i => Math.max(...parti.map(s => s.b[i] + s.b[i + 3])));
      const t = {id: id + (p && '-' + p), virt: true, k, ro, la, c, cuv, n: note, s: p, g: f.g, f: f.f, src: f.src, fid: f.fid, in: x.unul && k !== 'cerebel' ? n.p : k, supr: !!x.supr, ad: x.ad, fata: f, parti, nr: LISTA.length + 1 + INTREGI.length, gir: !!x.gir, b: [...lo, ...hi.map((h, i) => h - lo[i])], p: [0, 1, 2].map(i => Math.round(parti.reduce((q, s) => q + s.p[i], 0) / parti.length))};
      if (S.has(t.id)) throw new Error('ID dublu ' + t.id); INTREGI.push(t); W.push(t); S.set(t.id, t); if (x.gir) parti.forEach((s, i) => { s.gir = t; s.cs = SUBDIV[i % SUBDIV.length]; }); if (!x.gir || k === 'cxi') parti.forEach(s => s.ans = t); else t.ans = f.ans; for (let q = n; q; q = NOD.get(q.p)) q.set.add(t.id);
    }
    if (W[1]) { W[0].per = W[1]; W[1].per = W[0]; }
  }
}
/* Structuri compuse care nu au o suprafață proprie: părțile lor rămân desenate, dar cu o singură culoare, și se aleg împreună.
   `supr`: pe suprafața 3D părțile rămân delimitate și se pot atinge una câte una (girusurile, lobulii). `ad`: grupurile din interior, care apar doar la cerere.
   `gir`: girusurile pe care sursa le împarte în mai multe arii. Pe suprafață sunt o singură piesă, fără contururi în interior; părțile au culori proprii (`SUBDIV`) doar când sunt cerute. `fata`: partea de care se leagă numele. */
const SUBDIV = ['#e3b04b', '#5fa8c4', '#9a74c0', '#7db56c', '#e07f5c'];
const INTREGI = [], ANSAMBLU = {
  cxf: ['Lobul frontal', 'Lobus frontalis', '#dba184', 'girusurile', 'Mișcarea voluntară, vorbirea (aria Broca), planificarea și controlul comportamentului.', {supr: 1}],
  cxp: ['Lobul parietal', 'Lobus parietalis', '#93b0cc', 'girusurile', 'Sensibilitatea corpului, poziția în spațiu și atenția.', {supr: 1}],
  cxt: ['Lobul temporal', 'Lobus temporalis', '#95b783', 'girusurile', 'Auzul, înțelegerea limbajului, recunoașterea obiectelor și a fețelor.', {supr: 1}],
  cxo: ['Lobul occipital', 'Lobus occipitalis', '#b494c6', 'girusurile', 'Vederea: cortexul vizual primar se află în jurul șanțului calcarin.', {supr: 1}],
  cxi: ['Insula', 'Lobus insularis', '#d9ab55', 'subdiviziunile', 'Gustul, durerea și starea organelor interne. Este acoperită de lobii frontal, parietal și temporal.', {gir: 1, fata: /^gyri-breves/}],
  cxl: ['Lobul limbic', 'Lobus limbicus', '#cd8fab', 'girusurile', 'Emoție, motivație și memorie: girusul cingular și girusul parahipocampic.', {supr: 1}],
  pallidum: ['Globul palid', 'Globus pallidus', '#a06ac6', 'segmentele', 'Segmentul medial este ieșirea principală a nucleilor bazali spre talamus.'],
  mezencefal: ['Mezencefal', 'Mesencephalon totum', '#c98f7c', 'nucleii', 'Conține substanța neagră, nucleul roșu, coliculii și nucleii nervilor III și IV.', {unul: 1, ad: ['bn', 'cn']}],
  punte: ['Punte', 'Pons totus', '#cfae85', 'nucleii', 'Leagă scoarța cerebrală de cerebel. Conține nuclei ai nervilor V-VIII și locus coeruleus.', {unul: 1, ad: ['bn', 'cn']}],
  bulb: ['Bulb rahidian', 'Medulla oblongata tota', '#c7a0a0', 'nucleii', 'Reglează respirația și circulația. Aici se încrucișează cea mai mare parte a căii piramidale.', {unul: 1, ad: ['bn', 'cn']}],
  cerebel: ['Scoarța cerebelului', 'Cortex cerebelli', '#c98a72', 'lobulii', 'Coordonează mișcarea, echilibrul și învățarea motorie.', {unul: 1, supr: 1, g: ['cbl']}],
  cbn: ['Nucleii cerebelului', 'Nuclei cerebelli', '#c058b0', 'nucleii', 'Ieșirea cerebelului: dințat, interpuși și fastigial.'],
  calos: ['Corpul calos', 'Corpus callosum', '#d67f9c', 'segmentele', 'Cea mai mare comisură: leagă cele două emisfere.', {unul: 1}],
  'comisura-anterioara': ['Comisura anterioară', 'Commissura anterior tota', '#d2786f', 'părțile', 'Leagă lobii temporali și căile olfactive din cele două emisfere.', {unul: 1}],
  cingulum: ['Cingulum', 'Cingulum', '#cdcf69', 'părțile', 'Fascicul lung din girusul cingular până în regiunea parahipocampică.'],
  fls: ['Fasciculul longitudinal superior', 'Fasciculus longitudinalis superior', '#d9b07c', 'ramurile', 'Leagă lobul frontal de lobul parietal.'],
  fornixul: ['Fornixul', 'Fornix totus', '#d8c77a', 'părțile', 'Leagă hipocampul de corpii mamilari și de aria septală.', {unul: 1}],
  corticostriate: ['Fibrele corticostriate', 'Fibrae corticostriatae', '#6a93d8', 'părțile', 'Aduc semnalul scoarței la caudat și putamen.'],
  'radiatii-talamice': ['Radiațiile talamice', 'Radiationes thalami', '#64cdbd', 'părțile', 'Leagă talamusul de scoarță, în ambele sensuri.'],
  corticopontine: ['Fibrele corticopontine', 'Tractus corticopontini', '#7a7fdc', 'părțile', 'Duc informația scoarței la punte, de unde ajunge la cerebel.'],
  dentatorubro: ['Tractul dentatorubrotalamic', 'Tractus dentatorubrothalamicus', '#7cc473', 'părțile', 'Calea principală de ieșire a cerebelului spre nucleul roșu și talamus.', {unul: 1}],
  hipofiza: ['Hipofiza', 'Hypophysis', '#d89068', 'lobii', 'Glanda controlată de hipotalamus: lobul anterior și cel posterior.', {unul: 1}],
  ms: ['Măduva spinării', 'Medulla spinalis', '#dcb99a', 'segmentele', 'Are 31 de segmente la om; în model sunt cele de la C1 la S5.', {unul: 1}],
  mg: ['Substanța cenușie a măduvei', 'Substantia grisea medullae spinalis', '#b96f88', 'coarnele', 'Cornul anterior este motor, cel posterior este senzitiv.', {unul: 1}],
  ey: ['Ochiul', 'Oculus', '#dfe3e0', 'părțile', 'Globul ocular, cu corneea, irisul, cristalinul și retina.'],
  er: ['Urechea', 'Auris', '#cf9f90', 'părțile', 'Urechea medie și internă.'],
  'frontal-inferior': ['Girus frontal inferior', 'Gyrus frontalis inferior', '#d98f80', 'subdiviziunile', 'Are trei părți: operculară, triunghiulară și orbitală, separate de ramurile șanțului lateral. În emisfera dominantă, primele două formează aria Broca.', {gir: 1, fata: /triangularis/}],
  precentral: ['Șanț precentral', 'Sulcus precentralis', '#b0694a', 'subdiviziunile', 'Mărginește în față aria motorie primară. De obicei este întrerupt, de aceea are o parte superioară și una inferioară.', {gir: 1, fata: /inferior/}],
  cingular: ['Girus cingular', 'Gyrus cinguli', '#cc8fae', 'subdiviziunile', 'Înconjoară corpul calos. Partea anterioară ține de emoție și motivație, cea mijlocie de alegerea răspunsului, iar cea posterioară de memorie. Istmul îl leagă de girusul parahipocampal.', {gir: 1, fata: /media-anterior/}],
  'temporal-superior': ['Girus temporal superior', 'Gyrus temporalis superior', '#98ba83', 'subdiviziunile', 'Cuprinde cortexul auditiv primar (girusul Heschl), planul polar și planul temporal, ascunse în șanțul lateral. În emisfera dominantă, partea posterioară corespunde ariei Wernicke.', {gir: 1, id: 'gyrus-temporalis-superior-totus', fata: /^gyrus-temporalis/}]
};
/* Trunchiul are două feluri de părți, cerute separat: nucleii din interior (`ad`) și relieful de la suprafață (piramide, olive, coliculi, trigonuri…), care este împărțirea pieselor din grupul `bs`. */
const RELIEF = ['mezencefal', 'punte', 'bulb'], cuRelief = k => st.det.has(k + '-relief') || st.sel?.g === 'bs' && !st.sel.virt && st.sel.ans?.k === k;
const unit = s => !!s.ans && !(s.g === 'bs' ? cuRelief(s.ans.k) : separat(s.ans.k)) && (!s.ans.ad?.includes(s.g) || inVedere(s.ans.fata)); // se arată acum ca parte a întregului?
const desfacut = s => !!s.gir && !s.virt && separat(s.gir.k), girus = s => s.gir && !s.virt && !desfacut(s) ? s.gir : s; // girusul cu mai multe părți: întreg sau pe subdiviziuni
const inIntreg = s => desfacut(s) ? s : unit(s) ? s.ans : s.gir && !s.virt ? s.gir : s.tot && !exista(s) ? s.tot : s; // ce structură îl reprezintă acum pe s
const parti = s => s.virt ? s.parti : [s];
/* Talamusul, hipotalamusul, hipocampul, amigdala și masa substanței albe apar ca o singură structură pe fiecare parte. Nucleii sau segmentele se văd separat în vederile lor, cu butonul „Arată nucleii”
   sau când este ales ori izolat chiar un nucleu. `tot` duce de la nucleu la întreg, `parti` invers. */
const INTREG = {th: 'thalamus', hy: 'hypothalamus', hp: 'hippocampus', am: 'corpus-amygdaloideum', wm: 'substantia-alba-hemispherii-cerebri'}, PARTILE = {hp: 'segmentele', wm: 'structurile'};
const separat = g => st.det.has(g) || st.sel?.ans?.k === g && st.sel.g !== 'bs' || !st.sel?.virt && st.sel?.gir?.k === g || !!st.sel?.tot && st.sel.g === g || !!INTREG[g] && !!st.nod && st.nod.toate[0]?.g === g && st.nod.toate.every(s => s.tot);
const exista = s => s.ans?.ad?.includes(s.g) ? separat(s.ans.k) || !inVedere(s.ans.fata) && !st.iso?.has(s.ans.fata.id) || !!st.iso?.has(s.id) && !st.iso.has(s.ans.fata.id) : s.tot ? separat(s.g) || !!st.iso?.has(s.id) && !st.iso.has(s.tot.id) : !s.parti || s.g === 'hy' || !separat(s.g);
/* Un lobul al cerebelului este o singură bandă, din emisfera stângă prin vermis până în cea dreaptă. Are trei structuri în catalog, dar se alege, se ascunde și se izolează ca un tot. */
const lobul = s => s.g === 'cbl' && !s.virt ? GR.cbl.filter(x => x.la === s.la) : [s];
const NUMEV = {'VI ': ['declive', 'lobul simplu'], 'crus I ': ['folium', 'lobul semilunar superior'], 'crus II ': ['tuber', 'lobul semilunar inferior'], 'VIIB': ['tuber', 'lobul gracil'], 'VIIIA': ['piramida', 'lobul biventer'], 'VIIIB': ['piramida', 'lobul biventer'], 'IX': ['uvula', 'tonsila cerebeloasă']};
function notaLobul(s) {
  if (s.g !== 'cbl' || s.virt) return []; const k = Object.keys(NUMEV).find(k => s.ro.includes((k.startsWith('crus') ? '' : 'Lobulul ') + k)), n = NUMEV[k];
  const t = n ? `Lobulul este o bandă continuă, evidențiată toată: în vermis se numește ${n[0]}, iar în emisferă ${n[1]}.` : /Lobulul X /.test(s.ro) ? 'Nodulusul este în vermis, iar floculii în lateral. Se leagă printr-un peduncul subțire, ascuns sub tonsile, de aceea la suprafață par separați.' : 'Lobulul este o bandă continuă, care trece peste vermis dintr-o emisferă în cealaltă.';
  return [el('p', {textContent: t})];
}
const cuParti = l => l.flatMap(s => s.virt ? s.parti : s.parti && !separat(s.g) ? [s, ...s.parti] : [s]);
function comutaNuclei(g) {
  if (RELIEF.includes(g)) { // nucleii trunchiului: aduși la vedere, iar suprafața devine transparentă
    const da = !separat(g), P = NOD.get(g).toate; if (st.sel?.ans?.k === g) st.sel = st.sel.ans; st.det[da ? 'add' : 'delete'](g); if (da) { arata(P.filter(s => s.g !== 'bs')); st.opT ??= new Map(); P.filter(s => s.g === 'bs').forEach(s => { if (opac(s) > .4) { st.opT.set(s.id, st.ops.get(s.id)); st.ops.set(s.id, .3); } }); }
    else P.forEach(s => { if (st.opT?.has(s.id)) { const o = st.opT.get(s.id); o == null ? st.ops.delete(s.id) : st.ops.set(s.id, o); st.opT.delete(s.id); } }); dupaSchimbare(); st.nod ? fisaNod(st.nod) : fisa(); return;
  }
  if (ANSAMBLU[g]) { const da = !separat(g); if (st.sel?.ans?.k === g) st.sel = st.sel.ans; else if (!st.sel?.virt && st.sel?.gir?.k === g) st.sel = st.sel.gir; st.det[da ? 'add' : 'delete'](g); dupaSchimbare(); st.nod ? fisaNod(st.nod) : fisa(); return; }
  const da = !separat(g); if (st.sel?.tot) { st.sel = da ? st.sel : st.sel.tot; } da ? st.det.add(g) : st.det.delete(g);
  const T = GR[g].filter(s => s.parti); if (st.iso) T.forEach(t => { if (da ? st.iso.has(t.id) : t.parti.some(s => st.iso.has(s.id))) [t, ...t.parti].forEach(s => st.iso.add(s.id)); });
  if (da) T.forEach(t => { if (inVedere(t) && !t.parti.some(inVedere)) arata(t.parti); }); dupaSchimbare(); st.nod ? fisaNod(st.nod) : fisa();
}
function comutaRelief(k) {
  const l = k === 'trunchi' ? RELIEF : [k], da = !l.every(cuRelief); if (st.sel?.g === 'bs' && !st.sel.virt) st.sel = st.sel.ans; l.forEach(x => st.det[da ? 'add' : 'delete'](x + '-relief'));
  if (da) l.forEach(x => arata(NOD.get(x).toate.filter(s => s.g === 'bs'))); dupaSchimbare(); st.nod ? fisaNod(st.nod) : fisa();
}
const butonRelief = k => bt((k === 'trunchi' ? RELIEF : [k]).every(cuRelief) ? 'Arată fără relief' : 'Arată relieful', () => comutaRelief(k), 'lat');
const butoaneParti = k => k === 'trunchi' ? [butonRelief(k)] : INTREG[k] || ANSAMBLU[k] ? RELIEF.includes(k) ? [butonRelief(k), butonNuclei(k)] : [butonNuclei(k)] : [];
const butonNuclei = g => bt(separat(g) ? 'Arată ca întreg' : 'Arată ' + (ANSAMBLU[g]?.[3] || PARTILE[g] || 'nucleii'), () => comutaNuclei(g), 'lat');
const lant = id => { const r = []; for (let n = NOD.get(id); n; n = NOD.get(n.p)) r.unshift(n); return r; };
const CORTEX = ['cxf', 'cxp', 'cxt', 'cxo', 'cxi', 'cxl'];
const INVELIS = new Set([...CORTEX, 'cbl', 'wm', 'sk', 'me', 'tg', 'ms', 'bs']);
const ENCEFAL = new Set([...CORTEX, 'bg', 'am', 'hp', 'th', 'di', 'hy', 'wp', 'wa', 'wc', 'wk', 'wm', 'bs', 'bn', 'cn', 'cbl', 'cbn', 've']);

const SURSA = {
  E: 'Creier uman ex vivo, IRM 7T la 100 µm (Edlow 2019), redesenat la 0,2-0,4 mm; numele ariilor după Destrieux, SUIT și MASSP',
  L: 'Allen Human Reference Atlas 3D (Ding 2016, 2020)',
  U: 'Atlasul hipotalamusului (Neudorfer 2020, 990 de persoane, 0,25 mm)',
  M: 'Atlasul subcortical MASSP 2.0 (7T, 50 de persoane)', T: 'Segmentare FreeSurfer a nucleilor talamici pe șablonul ICBM 2009c',
  H: 'Segmentare FreeSurfer a hipocampului și amigdalei pe șablonul ICBM 2009c', A: 'Segmentare FreeSurfer (aseg) pe șablonul ICBM 2009c',
  B: 'Segmentare FreeSurfer a trunchiului pe șablonul ICBM 2009c', C: 'Atlasul cerebelos SUIT (Diedrichsen 2009)',
  F: 'Tractografie HCP1065 (Yeh 2022, 1065 de persoane)', P: 'Șablonul medular PAM50 (De Leener 2018)',
  D: 'Atlasul Harvard al rețelei de trezire, AAN 2.0 (Edlow și Kinney 2023, CC0)', X: 'Traseu construit pentru acest atlas, după reperele din Z-Anatomy',
  Y: 'Traseu calculat prin substanța albă a creierului scanat (Edlow 2019)',
  N: 'Z-Anatomy / BodyParts3D', V: 'Z-Anatomy / BodyParts3D', K: 'Z-Anatomy / BodyParts3D', G: 'Z-Anatomy / BodyParts3D', R: 'Z-Anatomy / BodyParts3D',
};
const PRECIZIE = {
  S: ['#74e6d3', 'Segmentată din date IRM.'],
  T: ['#8fc7ff', 'Reconstruită prin tractografie. Arată traiectul probabil al fibrelor, nu axoni individuali.'],
  L: ['#a9b8ff', 'Traseu calculat între două puncte cunoscute, prin substanța albă a creierului scanat. Arată drumul probabil al fibrelor, nu axoni măsurați.'],
  M: ['#f1cf6b', 'Model anatomic al unui singur corp de referință. Traiectul individual poate varia.'],
  A: ['#ffa36b', 'Aproximată: în sursă are sub 20 mm³, deci forma ei nu este sigură.'],
  R: ['#c9dd8a', 'Așezată pe imaginile creierului scanat, după reperele din jur. Forma este simplificată.'],
  P: ['#ff8a80', 'Poziție schematică: locul este orientativ, iar forma este simplificată.'],
};
const LAT = {s: 'stânga', d: 'dreapta', v: 'vermis', '': ''};

/* ---------- scena ---------- */
const cv = $('scena');
let R;
try { R = new THREE.WebGLRenderer({canvas: cv, alpha: true, antialias: true, stencil: true, powerPreference: 'high-performance'}); }
catch (e) { $('incarca-t').textContent = 'Browserul nu a putut porni WebGL 2. Încearcă un browser actualizat, cu accelerarea grafică pornită.'; throw e; }
const mobil = matchMedia('(max-width:820px),(max-height:480px)');
const calm = matchMedia('(prefers-reduced-motion:reduce)');
/* Unele browsere (Brave) raportează densitatea 1 și pe ecrane dense, iar imaginea iese cu pixeli mari. Pe telefoane pornim de la 2, iar în rest corectează ResizeObserver de la final. */
let CLAR = matchMedia('(pointer:coarse)').matches ? 2 : Math.min(devicePixelRatio || 1, 2), clar = CLAR, clarM = CLAR; R.setPixelRatio(CLAR);
function claritate(q) { if (q !== clar) { clar = q; R.setPixelRatio(q); } }
R.localClippingEnabled = true;
const scena = new THREE.Scene(); // fără fond: în spate se vede galaxia (js/galaxie.js) sau culoarea paginii
const cam = new THREE.PerspectiveCamera(32, 1, 1, 12000);
scena.add(new THREE.HemisphereLight('#fff1ea', '#2b2333', .82));
const contra = new THREE.DirectionalLight('#8fb4ff', .55); contra.position.set(.9, -.25, .35); cam.add(contra, contra.target); contra.target.position.set(0, 0, -1);
const lum = new THREE.DirectionalLight('#fffaf4', 2.75); lum.position.set(-.5, .8, 1); cam.add(lum, lum.target); lum.target.position.set(0, 0, -1); scena.add(cam);
const ctl = new OrbitControls(cam, cv); ctl.enableDamping = !calm.matches; ctl.dampingFactor = .12; ctl.minDistance = 8; ctl.maxDistance = 6000; ctl.zoomToCursor = true;
const radacina = new THREE.Group(); scena.add(radacina);
let murdar = true; const redeseneaza = () => { murdar = true; };
ctl.addEventListener('change', redeseneaza);

/* ---------- date ---------- */
const S = new Map(); let LISTA = [], META, Tm, Ti; const VER = new URL(import.meta.url).search; // versiunea din index.html, ca datele să fie mereu de aceeași vârstă cu codul
const plan = new THREE.Plane(new THREE.Vector3(1, 0, 0), 0);
const st = {gr: new Set(), op: {}, ops: new Map(), ascunse: new Set(), scoase: new Set(), pasi: [], nod: null, baza: 1, nume: true, limite: true, et: null, emi: 'sd', det: new Set(), desfC: new Set(), iso: null, sel: null, sec: {ax: '', v: {x: -3, y: -18, z: 4, c: .22}, inv: {x: false, y: false, z: false, c: false}, irm: true, et: true, dif: true, alba: true}, vedere: null, nat: true};

/* Pe o rețea slabă o cerere poate cădea; se reia de două ori înainte de a renunța. */
async function octeti(cale, pas) {
  for (let i = 0; ; i++) try { return await citeste(cale, pas); } catch (e) { if (i === 2) throw e; await new Promise(f => setTimeout(f, 700 * 3 ** i)); }
}
async function citeste(cale, pas) {
  const r = await fetch(cale); if (!r.ok) throw new Error(cale + ': ' + r.status);
  let b;
  if (r.body && pas) { const c = []; let n = 0; const rd = r.body.getReader(); for (;;) { const {done, value} = await rd.read(); if (done) break; c.push(value); n += value.length; pas(n); } b = new Uint8Array(n); let o = 0; for (const x of c) { b.set(x, o); o += x.length; } }
  else b = new Uint8Array(await r.arrayBuffer());
  if (b[0] === 0x1f && b[1] === 0x8b) b = new Uint8Array(await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());
  return b;
}
const inLucru = new Map(); let total = 0, primit = 0;
function progres() { const n = inLucru.size; $('incarca').hidden = !n; $('incarca-b').style.width = (total ? Math.min(100, primit / total * 100) : 0) + '%'; $('incarca-t').textContent = n ? 'Se încarcă ' + [...inLucru.values()].join(', ') + '…' : ''; if (!n) total = primit = 0; }
const PARTI_G = {'alba-regiuni': ['wm'], 'nuclei-parti': ['th', 'hp', 'am', 'hy']};
const NUMEF = {'nuclei-parti': 'nucleii mici', cortex: 'cortexul', nuclei: 'nucleii', 'alba-regiuni': 'structurile substanței albe', cai: 'căile', alba: 'substanța albă', trunchi: 'trunchiul', cerebel: 'cerebelul', ventriculi: 'ventriculii', meninge: 'meningele', 'nervi-cranieni': 'nervii cranieni', maduva: 'măduva', 'nervi-spinali': 'nervii spinali', vase: 'vasele', simt: 'organele de simț', schelet: 'scheletul', corp: 'suprafața corpului', irm: 'imaginea IRM'};
const fisiere = new Map();
function aduce(f) {
  if (!fisiere.has(f)) {
    total += META.marime[f] || 0; inLucru.set(f, NUMEF[f] || f); progres(); let ult = 0;
    fisiere.set(f, octeti(`data/${f}.bin?${META.marime[f]}`, n => { primit += n - ult; ult = n; progres(); }).then(b => { for (const s of LISTA) if (s.f === f) construieste(s, b); })
      .catch(e => { fisiere.delete(f); console.error(e); $('eticheta').hidden = true; anunta('Nu am putut încărca ' + (NUMEF[f] || f) + '. Verifică internetul și încearcă din nou.'); })
      .finally(() => { inLucru.delete(f); progres(); aplica(); }));
  }
  return fisiere.get(f);
}
function anunta(t) { $('incarca').hidden = false; $('incarca-t').textContent = t; setTimeout(progres, 5000); }

/* Formatul fișierelor .bin este descris în README. */
function construieste(s, B) {
  let o = s.o; const n = s.nv, [bx, by, bz, ex, ey, ez] = s.b, L = s.q, h = s.h || .003;
  const u16 = k => { const a = new Uint16Array(k); for (let i = 0; i < k; i++) a[i] = B[o + i] | B[o + k + i] << 8; o += 2 * k; return a; };
  const zz = v => (v >>> 1) ^ -(v & 1);
  const pos = new Float32Array(n * 3), g = new THREE.BufferGeometry();
  const lin = s.ln ? u16(s.ln) : null;
  for (let c = 0; c < 3; c++) { const a = u16(n); let x = 0; for (let i = 0; i < n; i++) { x = (x + zz(a[i])) & 65535; pos[i * 3 + c] = (L[c] + x) * h; } }
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  let m;
  if (lin) {
    const tan = new Int8Array(n * 4), ix = new Uint32Array((n - s.ln) * 2); let p = 0, k = 0;
    for (let l = 0; l < s.ln; l++) {
      const w = ((l * 7919) % 97) / 97 * 127;
      for (let i = 0; i < lin[l]; i++) {
        const a = p + Math.max(0, i - 1), b = p + Math.min(lin[l] - 1, i + 1); const d = [0, 1, 2].map(c => pos[b * 3 + c] - pos[a * 3 + c]), q = Math.hypot(...d) || 1;
        for (let c = 0; c < 3; c++) tan[(p + i) * 4 + c] = d[c] / q * 127; tan[(p + i) * 4 + 3] = w;
        if (i) { ix[k++] = p + i - 1; ix[k++] = p + i; }
      }
      p += lin[l];
    }
    g.setAttribute('tan', new THREE.BufferAttribute(tan, 4, true)); g.setIndex(new THREE.BufferAttribute(ix, 1));
    m = new THREE.LineSegments(g, matFibre(s.c));
  } else {
    if (s.nn) { const nr = new Int8Array(n * 3); for (let c = 0; c < 3; c++) { let x = 0; for (let i = 0; i < n; i++) { x = (x + B[o++]) & 255; nr[i * 3 + c] = x << 24 >> 24; } } g.setAttribute('normal', new THREE.BufferAttribute(nr, 3, true)); }
    if (s.ao) { const q = new Uint8Array(n); let x = 0; for (let i = 0; i < n; i++) q[i] = x = (x + B[o++]) & 255; g.setAttribute('ao', new THREE.BufferAttribute(q, 1, true)); if (s.li === 2) { g.setAttribute('lim', new THREE.BufferAttribute(q, 1, true)); g.setAttribute('ao', new THREE.BufferAttribute(new Uint8Array(n).fill(255), 1, true)); } else if (s.li) { const l = new Uint8Array(n); for (let i = 0; i < n; i++) l[i] = q[i] & 1; g.setAttribute('lim', new THREE.BufferAttribute(l, 1)); } }
    const u32 = k => { const a = new Uint32Array(k); for (let i = 0; i < k; i++) a[i] = B[o + i] | B[o + k + i] << 8 | B[o + 2 * k + i] << 16; o += 4 * k; return a; }, rd = s.w ? u32 : u16;
    const t = s.nt, a = rd(t), b = rd(t), c = rd(t), ix = new (s.w ? Uint32Array : Uint16Array)(t * 3); let x = 0;
    for (let i = 0; i < t; i++) { x += a[i]; ix[i * 3] = x; ix[i * 3 + 1] = x + b[i]; ix[i * 3 + 2] = x + c[i]; }
    g.setIndex(new THREE.BufferAttribute(ix, 1)); if (!s.nn) g.computeVertexNormals();
    m = new THREE.Mesh(g, matSolid(s.c, s.ao, s.li && (s.li === 2 ? 'd' : s.g === 'cbl' ? '.22' : '.60'), !FARA_GRAUNTE.has(s.g), /^(sclera|cornea|retina)-/.test(s.id)));
  }
  g.boundingBox = new THREE.Box3(new THREE.Vector3(bx, by, bz), new THREE.Vector3(bx + ex, by + ey, bz + ez)); g.boundingSphere = g.boundingBox.getBoundingSphere(new THREE.Sphere());
  m.matrixAutoUpdate = false; m.userData.s = s; m.visible = false; s.m = m; radacina.add(m);
}
/* Fețele de tăietură. Suprafețele scoarței, ale cerebelului și ale trunchiului sunt învelișuri; când o parte este scoasă sau izolată, granița ei cu vecinii se închide cu o față pe care se vede
   panglica de substanță cenușie și substanța albă. `taieturi.json` spune între ce structuri stă fiecare față: se desenează doar cele cu o singură parte la vedere. Fișierele se aduc la prima nevoie. */
const TAI = {}, MIEZ = {s: 'substantia-alba-hemispherii-cerebri-s', d: 'substantia-alba-hemispherii-cerebri-d', cbl: 'corpus-medullare-cerebelli-arbor-vitae'}, TAIAT = {s: ['#c4857a', '#ecdcc2'], d: ['#c4857a', '#ecdcc2'], cbl: ['#a9685a', '#ecdcc2'], bs: ['#b98572', '#e2c7a4'], ms: ['#b5705d', '#e8d9bd']};
const dosar = s => s.g === 'cbl' ? 'cbl' : s.g === 'bs' || s.g === 'ms' ? s.g : CORTEX.includes(s.g) ? s.s : null;
function matTaietura(k) {
  const m = new THREE.MeshStandardMaterial({color: '#fff', roughness: .62, metalness: 0, side: THREE.DoubleSide, polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1}), [cen, alb] = TAIAT[k].map(c => new THREE.Color(c));
  m.onBeforeCompile = p => {
    p.uniforms.cen = {value: cen}; p.uniforms.alb = {value: alb};
    p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute float ad,gol; varying float vAd,vGol; varying vec3 vLoc;').replace('#include <begin_vertex>', '#include <begin_vertex>\n vAd=ad*6.-3.; vGol=gol; vLoc=position;');
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nvarying float vAd,vGol; varying vec3 vLoc; uniform vec3 cen,alb;\nfloat gz(vec3 p){ vec3 i=floor(p); p=fract(p); p=p*p*(3.-2.*p); vec4 a=vec4(0.,1.,0.,1.)+i.xxxx, b=vec4(0.,0.,1.,1.)+i.yyyy; vec4 h0=fract(sin(a*127.1+b*311.7+i.z*74.7)*4375.85), h1=fract(sin(a*127.1+b*311.7+(i.z+1.)*74.7)*4375.85); vec4 h=mix(h0,h1,p.z); return mix(mix(h.x,h.y,p.x),mix(h.z,h.w,p.x),p.y); }')
      .replace('#include <color_fragment>', '#include <color_fragment>\n float lat=max(fwidth(vAd),.08); diffuseColor.rgb*=mix(mix(cen,alb,smoothstep(-lat,lat,vAd)),vec3(.13,.16,.19),vGol)*(.95+.1*gz(vLoc*1.6));');
  };
  m.customProgramCacheKey = () => 'taietura'; return m;
}
/* Emisferele: culoarea fiecărui punct al tăieturii se citește din creierul scanat. `tes` este o textură 3D (R: intensitatea normalizată, 0 alb și 1 cenușiu; G: distanța până la suprafața scoarței),
   iar ce iese din țesut nu se desenează, deci marginea tăieturii urmează exact suprafața. Fața mediană (`fel` 1) are propria imagine, la 0,1 mm. */
function matTesut(e, tes) {
  const m = new THREE.MeshStandardMaterial({color: '#fff', roughness: .58, metalness: 0, side: THREE.DoubleSide, polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1}), u = m.userData.u = {tes: {value: tes}, sp: {value: Ti}, o: {value: new THREE.Vector3(...e.tesut.o)}, dim: {value: new THREE.Vector3(...e.tesut.n).multiplyScalar(e.tesut.pas)}, pas: {value: e.tesut.pas}};
  m.onBeforeCompile = p => {
    Object.assign(p.uniforms, u); p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nuniform mat4 sp; varying vec3 vM;').replace('#include <begin_vertex>', '#include <begin_vertex>\n vM=(sp*vec4(position,1.)).xyz;');
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nuniform mediump sampler3D tes; uniform vec3 o,dim; uniform float pas; varying vec3 vM;')
      .replace('#include <color_fragment>', `#include <color_fragment>
 vec2 ts=texture(tes,(vM-o+pas*.5)/dim).rg; float ni=ts.r*2.1-.6, ds=(ts.g-.5)*3.2; if(ds<0.) discard;
 float lt=max(fwidth(ni)*.6,.16), ce=smoothstep(.5-lt,.5+lt,ni); vec3 al=mix(vec3(.965,.915,.83),vec3(.87,.755,.64),clamp((ni+.15)*1.1,0.,1.)), cn=mix(vec3(.80,.56,.48),vec3(.70,.43,.385),clamp((ni-.6)*1.1,0.,1.));
 vec3 cl=mix(al,cn,ce); cl=mix(vec3(.60,.27,.26),cl,smoothstep(.05,.42,ds)); diffuseColor.rgb*=pow(cl,vec3(2.2));`);
  };
  m.customProgramCacheKey = () => 'tesut'; return m;
}
function matMedian(e, tx) {
  const m = new THREE.MeshStandardMaterial({color: '#fff', roughness: .55, metalness: 0, side: THREE.DoubleSide}), [y0, z0, ly, lz] = e.median, u = {im: {value: tx}, sp: {value: Ti}, cadru: {value: new THREE.Vector4(y0, z0, ly, lz)}};
  m.onBeforeCompile = p => {
    Object.assign(p.uniforms, u); p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nuniform mat4 sp; uniform vec4 cadru; varying vec2 vU;').replace('#include <begin_vertex>', '#include <begin_vertex>\n vU=((sp*vec4(position,1.)).yz-cadru.xy)/cadru.zw;');
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nuniform sampler2D im; varying vec2 vU;').replace('#include <color_fragment>', '#include <color_fragment>\n vec4 tm=texture2D(im,vU); if(tm.a<.5) discard; diffuseColor.rgb*=tm.rgb;');
  };
  m.customProgramCacheKey = () => 'median'; return m;
}
async function aduceTesut(k, e) {
  const {n: [X, Y, Z], col, fis} = e.tesut, V = new Uint8Array(X * Y * Z * 2), cx = document.createElement('canvas').getContext('2d', {willReadFrequently: true});
  await Promise.all(fis.map(async ([c, de, la, m], f) => { // plăcile sunt feliile axiale, aranjate pe rânduri
    const im = await createImageBitmap(new Blob([await octeti(`data/tesut-${k}-${f}.webp?${m}`)], {type: 'image/webp'}), {colorSpaceConversion: 'none'}); cx.canvas.width = im.width; cx.canvas.height = im.height; cx.drawImage(im, 0, 0); im.close();
    for (let z = de; z < la; z++) { const i = z - de, d = cx.getImageData(i % col * X, (i / col | 0) * Y, X, Y).data; let q = z * X * Y * 2 + c; for (let p = 0; p < d.length; p += 4, q += 2) V[q] = d[p]; }
  })); cx.canvas.width = cx.canvas.height = 1;
  const t = new THREE.Data3DTexture(V, X, Y, Z); t.format = THREE.RGFormat; t.minFilter = t.magFilter = THREE.LinearFilter; t.unpackAlignment = 1; t.needsUpdate = true; t.onUpdate = () => { t.source.data.data = null; t.onUpdate = null; };
  return t;
}
async function imagineMediana(k, e) {
  const im = await createImageBitmap(new Blob([await octeti(`data/median-${k}.webp?${e.median[4]}`)], {type: 'image/webp'}), {imageOrientation: 'flipY', premultiplyAlpha: 'none'}), t = new THREE.Texture(im); t.flipY = false; t.colorSpace = THREE.SRGBColorSpace; t.anisotropy = 4; t.generateMipmaps = true; t.minFilter = THREE.LinearMipmapLinearFilter; t.needsUpdate = true; return t;
}
function aduceTaietura(k) {
  if (TAI[k]) return; TAI[k] = {};
  (TAI.lista ||= octeti('data/taieturi.json' + VER).then(b => JSON.parse(new TextDecoder().decode(b)))).then(async j => {
    const e = j[k], B = await octeti(`data/taieturi-${k}.bin?${e.m}`), n = e.nv, t = e.nt; let o = 0; const zz = v => (v >>> 1) ^ -(v & 1);
    const pos = new Float32Array(n * 3), g = new THREE.BufferGeometry();
    for (let c = 0; c < 3; c++, o += 2 * n) { let x = 0; for (let i = 0; i < n; i++) { x = (x + zz(B[o + i] | B[o + n + i] << 8)) & 65535; pos[i * 3 + c] = (e.q[c] + x) * e.h; } }
    const ad = new Uint8Array(n); let x = 0; for (let i = 0; i < n; i++) ad[i] = x = (x + B[o++]) & 255; const cv = new Uint8Array(n); x = 0; for (let i = 0; i < n; i++) cv[i] = x = (x + B[o++]) & 255;
    if (e.nn) { const no = new Int8Array(n * 3); for (let c = 0; c < 3; c++) { x = 0; for (let i = 0; i < n; i++) { x = (x + B[o++]) & 255; no[i * 3 + c] = x > 127 ? x - 256 : x; } } g.setAttribute('normal', new THREE.BufferAttribute(no, 3, true)); }
    const rd = () => { const a = new Int32Array(t); for (let i = 0; i < t; i++) a[i] = zz((B[o + i] | B[o + t + i] << 8 | B[o + 2 * t + i] << 16 | B[o + 3 * t + i] << 24) >>> 0); o += 4 * t; return a; };
    const a = rd(), b = rd(), c = rd(), ix = new Uint32Array(t * 3); x = 0; for (let i = 0; i < t; i++) { x += a[i]; ix[i * 3] = x; ix[i * 3 + 1] = x + b[i]; ix[i * 3 + 2] = x + c[i]; }
    g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('ad', new THREE.BufferAttribute(ad, 1, true)); g.setAttribute('gol', new THREE.BufferAttribute(cv, 1, true)); g.setIndex(new THREE.BufferAttribute(ix, 1)); if (!e.nn) g.computeVertexNormals();
    let i0 = 0; const T = TAI[k]; T.ix = ix; T.p = e.p.map(([a, b, m, med = -1, fel = 0]) => { const r = {a: S.get(a), b: S.get(b), i: i0 * 3, n: m * 3, med, fel}; i0 += m; return r; }).filter(p => p.a);
    const [tx, te] = e.tesut ? await Promise.all([imagineMediana(k, e), aduceTesut(k, e)]) : [];
    T.m = (tx ? [0, 1, 2, 3] : [0, 1]).map(q => { const al = q & 1; const h = new THREE.BufferGeometry(); for (const q of ['position', 'normal', 'ad', 'gol']) h.setAttribute(q, g.getAttribute(q)); h.boundingBox = new THREE.Box3(new THREE.Vector3(...e.b.slice(0, 3)), new THREE.Vector3(e.b[0] + e.b[3], e.b[1] + e.b[4], e.b[2] + e.b[5])); h.boundingSphere = h.boundingBox.getBoundingSphere(new THREE.Sphere());
      const m = new THREE.Mesh(h, q > 1 ? matMedian(e, tx) : e.tesut ? matTesut(e, te) : matTaietura(k)); if (al) { m.material.emissive.set('#1f9c86'); m.material.emissiveIntensity = .75; } m.matrixAutoUpdate = false; m.visible = false; m.userData.tai = []; radacina.add(m); return m; });
    aplica();
  }).catch(e => { delete TAI[k]; delete TAI.lista; console.warn('Fețele de tăietură nu s-au încărcat:', e.message); });
}
const PROFUND = new Set(['th', 'hy', 'di', 've', 'bg', 'hp', 'am']), plin = s => !!s.m && s.m.visible && (s._o ?? 1) > .7;
const INCHIS = /^basis-pedunculi/; // piesele pline, închise de la sine: singure, nu au nevoie de față de tăietură
function aplicaTaieturi(taie, ales) {
  for (const k in TAIAT) {
    const c = MIEZ[k] && S.get(MIEZ[k]), T = TAI[k], coaja = LISTA.filter(s => dosar(s) === k), da = coaja.filter(plin), lipsa = da.length && (da.length < coaja.length || k === 'ms' && !plin(S.get('medulla-oblongata')));
    /* fața mediană: a doua emisferă sau trunchiul lipsește, deci corpul calos și diencefalul se văd tăiate; dacă nucleii sunt aduși la vedere, ei umplu locul */
    const pereche = k === 's' ? 'd' : k === 'd' ? 's' : '', profund = pereche && LISTA.some(s => PROFUND.has(s.g) && s.s !== pereche && plin(s)), deschis = pereche && da.length && !profund && (LISTA.some(s => dosar(s) === pereche && !plin(s)) || ['mesencephalon', 'pons'].some(i => !plin(S.get(i))));
    if (lipsa || deschis) aduceTaietura(k); if (!T?.m) continue;
    /* miezul este plin cât timp are scoarță în jur și nu a fost scos; atunci suprafața ondulată a substanței albe este înlocuită de fața tăieturii */
    const miez = !!((lipsa || deschis) && c && !separat('wm') && (st.iso ? st.iso.has(c.id) : !st.scoase.has(c.id)) && opac(c) > .7), are = s => !!s && (s === c ? miez : plin(s));
    if (miez && c.m) c.m.visible = false;
    const f = T.m.map(() => []); if (lipsa || deschis) for (const p of T.p) if (p.med >= 0) { if (miez && (p.med || !profund)) f[(ales(p.b) ? 1 : 0) + 2 * p.fel].push([p, p.b]); } else { const a = are(p.a), b = are(p.b), v = a ? p.a : p.b; if (a !== b && !INCHIS.test(v.id)) f[ales(v) ? 1 : 0].push([p, v]); }
    f.forEach((l, i) => {
      const m = T.m[i], ch = l.map(q => q[0].i).join(); m.visible = !!l.length; const pr = !!st.iso; if (m.material.transparent !== pr) { m.material.transparent = pr; m.material.forceSinglePass = true; m.material.needsUpdate = true; } m.renderOrder = pr ? 7 : 0; if (m.material.clippingPlanes !== taie) { m.material.clippingPlanes = taie; m.material.needsUpdate = true; }
      let n = 0; m.userData.tai = l.map(([p, s]) => ({s, pana: (n += p.n) / 3})); if (!l.length || m.userData.ch === ch) return; m.userData.ch = ch;
      const x = new Uint32Array(n); n = 0; for (const [p] of l) { x.set(T.ix.subarray(p.i, p.i + p.n), n); n += p.n; } m.geometry.setIndex(new THREE.BufferAttribute(x, 1));
    });
  }
}
const dinLovitura = i => i.object.userData.s || i.object.userData.tai.find(t => i.faceIndex < t.pana)?.s, taieturi = () => Object.keys(TAIAT).flatMap(k => TAI[k]?.m || []).filter(m => m.visible);
const LIMITE = {value: 1};
/* Grăuntele țesutului: pete slabe de 3-4 mm și un relief sub 1 mm, calculate din poziția în corp, ca suprafața să nu pară plastic. Este doar aspect, nu o măsurătoare.
   Se stinge treptat când structura este privită de departe și grăuntele ar fi mai mic decât un pixel. */
const GRAUNTE = 'varying vec3 vPt; uniform mediump sampler3D zgomot;\n#define zg(p) texture(zgomot,(p)/32.).r\n', ZGOMOT = {value: (() => { const d = new Uint8Array(32768); let a = 7; for (let i = 0; i < d.length; i++) { a = Math.imul(a ^ a >>> 15, 2246822519) + 0x9e3779b9 | 0; d[i] = (a ^ a >>> 13) & 255; } return Object.assign(new THREE.Data3DTexture(d, 32, 32, 32), {format: THREE.RedFormat, wrapS: THREE.RepeatWrapping, wrapT: THREE.RepeatWrapping, wrapR: THREE.RepeatWrapping, minFilter: THREE.LinearMipmapLinearFilter, magFilter: THREE.LinearFilter, generateMipmaps: true, unpackAlignment: 1, needsUpdate: true}); })()};
const FARA_GRAUNTE = new Set(['sk', 'sv', 'ey', 'er', 'me', 'tg', 've', 'ar', 'vn']);
function matSolid(c, ao, li, gr, coaja) { // `coaja`: înveliș deschis (sclera, retina), căruia i se vede interiorul fără să fie tăiat
  const m = new THREE.MeshStandardMaterial({color: c, roughness: gr ? .6 : ao ? .44 : .52, metalness: 0, side: THREE.DoubleSide});
  /* Fața interioară văzută prin tăietură se desenează plat, ca o suprafață secționată. Straturile transparente sunt mai dense la margine, ca o membrană.
     La suprafețele cu relief, `ao` (câtă lumină ajunge în șanț) întunecă și încălzește culoarea, iar `lim` marchează granița dintre arii. */
  m.onBeforeCompile = p => {
    p.uniforms.limite = LIMITE;
    p.fragmentShader = p.fragmentShader.replace('#include <opaque_fragment>', '#include <opaque_fragment>\n' + (coaja ? '' : ' if(!gl_FrontFacing) gl_FragColor.rgb = diffuse*.8 + totalEmissiveRadiance;\n') + ' if(opacity<.99){ float fr=1.-abs(dot(normal,normalize(vViewPosition))); gl_FragColor.a=min(1.,opacity*(.55+1.9*fr*fr)); }');
    if (gr) {
      p.uniforms.zgomot = ZGOMOT;
      p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nvarying vec3 vPt;').replace('#include <begin_vertex>', '#include <begin_vertex>\n vPt=position;');
      p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\n' + GRAUNTE).replace('#include <color_fragment>', `#include <color_fragment>
 float px=length(fwidth(vPt)), kM=1.-smoothstep(.8,2.4,px), kF=1.-smoothstep(.12,.45,px); float zM=zg(vPt*.5)-.5, zB=zg(vPt*1.7+5.), zF=kF*(zB*.5+zg(vPt*5.3+3.)*.5-.5);
 diffuseColor.rgb*=1.+kM*zM*vec3(.20,.30,.32)+kF*zF*vec3(.14,.18,.18);`)
        .replace('#include <normal_fragment_maps>', `#include <normal_fragment_maps>
 if(kF>0.){ float hb=zB*.045*kF; vec3 vx=dFdx(-vViewPosition),vy=dFdy(-vViewPosition),r1=cross(vy,normal),r2=cross(normal,vx); float dt=dot(vx,r1); vec3 gb=sign(dt)*(dFdx(hb)*r1+dFdy(hb)*r2); normal=normalize(abs(dt)*normal-gb); }`)
        .replace('#include <roughnessmap_fragment>', '#include <roughnessmap_fragment>\n roughnessFactor=clamp(roughnessFactor+zF*.35,.3,1.);');
    }
    if (!ao) return;
    p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute float ao; varying float vAo;' + (li ? 'attribute float lim; varying float vLim;' : '')).replace('#include <begin_vertex>', '#include <begin_vertex>\n vAo=ao;' + (li ? 'vLim=lim;' : ''));
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nvarying float vAo;' + (li ? 'varying float vLim; uniform float limite;' : '')).replace('#include <color_fragment>', '#include <color_fragment>\n diffuseColor.rgb*=mix(vec3(.20,.10,.09),vec3(1.),smoothstep(.10,.98,vAo));' + (li === 'd' ? 'float dm=vLim*2.5,am=max(fwidth(dm),1e-4),gm=max(.7*am,min(.13,1.5*am)); diffuseColor.rgb=mix(diffuseColor.rgb,vec3(.13,.05,.04),.86*limite*(1.-smoothstep(gm-am*.6,gm+am*.6,dm))*(1.-smoothstep(.5,1.4,am)));' : li ? `float dl=(1.-vLim)/max(fwidth(vLim),1e-4); diffuseColor.rgb=mix(diffuseColor.rgb,vec3(.20,.06,.045),${li}*limite*(1.-smoothstep(.6,1.6,dl))*(1.-smoothstep(.3,.75,fwidth(vLim))));` : '')).replace('#include <roughnessmap_fragment>', '#include <roughnessmap_fragment>\n roughnessFactor=mix(.95,roughnessFactor,vAo);');
  };
  m.customProgramCacheKey = () => (coaja ? 'c' : '') + (gr ? 'g' : '') + (ao ? li ? 'aol' + li : 'ao' : 'plin');
  return m;
}
/* Culorile naturale sunt cele ale unui creier irigat, ca în modelele AnatomyZone: scoarța roz-roșiatică, cerebelul brun, trunchiul și diencefalul bej-piersică, nervii gălbui.
   Fiecare structură păstrează doar o urmă (`URMA`) din culoarea ei de atlas, cât să se vadă unde se termină. Unde părțile unui întreg sunt cerute separat, urma este mai mare. */
const TESUT = {bg: '#c07a6b', am: '#c27d6c', hp: '#c88f77', th: '#cfa681', di: '#cfa280', hy: '#d09a7e', bn: '#a8634f', cn: '#a0543f', cbn: '#ab6b53', cbl: '#8a4b3f', wm: '#ecdcc2', bs: '#d7a98b', wa: '#e6d3b2', wp: '#e4d0af', wc: '#ead9bb', wk: '#dfc8a4',
  ve: '#8a9a9f', ms: '#d6b680', mg: '#b5705d', me: '#d3c4ae', nc: '#cdb75c', pr: '#ccb45a', pc: '#cdb75c', pb: '#cdb75c', pi: '#cdb75c', pl: '#cdb75c', ps: '#cdb75c', sy: '#c4a550', ar: '#a92a22', vn: '#4c639c', er: '#d2aa90'};
CORTEX.forEach(g => TESUT[g] = '#ca6668');
const URMA = {bg: .06, th: .03, hy: .06, am: .04, hp: .04, di: .08, bn: .12, cn: .12, cbn: .06, wa: .1, wp: .1, wc: .08, wk: .1, mw: .7, ey: 1, cbl: 0, wm: 0, bs: .04, ms: .04, me: .1, ar: .04, vn: .04, nc: .03, pr: .03, pc: .03, pb: .03, pi: 0, pl: .03, ps: .03, sy: .03, ve: .04, er: .2}, SEPARATE = {bn: .24, cn: .24, bs: .62, ms: .2, wa: .3, wp: .3, wc: .3, wk: .3, mg: .3, er: .5, cbn: .25, wm: .8, cbl: .82};
const ANUME = [[/^columna-fornicis/, '#e6d5b2'], [/^tractus-mammillothalamicus/, '#e0c9a0'], [/^campi-perizonales/, '#e3d1ab'], [/^lamina-terminalis/, '#d3b28f'], [/^substantia-grisea-periventricularis/, '#bd8f80'], [/^nucleus-caudatus/, '#c08a76'], [/^putamen/, '#a3614f'], [/^globus-pallidus-lateralis/, '#d9b78f'], [/^globus-pallidus-medialis/, '#e6cfae'], [/^nucleus-accumbens/, '#bd8a58'], [/^claustrum/, '#94808c'], [/^pontes-grisei/, '#b1766a'], [/^thalamus/, '#cbb083'], [/^corpus-amygdaloideum/, '#a86f78'], [/^hippocampus/, '#cf9f7a'], [/^iris/, '#6f4a2c'], [/^lens/, '#17151a'], [/^cornea/, '#dfeaf0'], [/^sclera/, '#ece6da'], [/^glandula-lacrimalis/, '#d9a58f'], [/^musculus/, '#a94f45'], [/^anulus-tendineus/, '#d8cdb4'], [/^discus-intervertebralis/, '#a9bcc2'], [/^plexus-choroideus/, '#9a4540'], [/^substantia-nigra/, '#5b4038'], [/^nucleus-ruber/, '#b3604f'], [/^glandula-pinealis/, '#b5806a'], [/^adenohypophysis|^hypophysis/, '#c58770'], [/^neurohypophysis/, '#d6b08e'], [/^(nervus-opticus|tractus-opticus|chiasma)/, '#d6c274'], [/^nervus-bulbus/, '#d2bd66']];
/* Nucleii hipotalamusului, când sunt desfăcuți: tonuri de țesut pe regiuni. Preoptică și supraoptică roșiatic, tuberală ocru, mamilară violaceu. */
const DESFACUT = [[/^nucleus-preopticus/, '#c4836f'], [/^nucleus-suprachiasmaticus/, '#7f4353'], [/^nucleus-supraopticus/, '#a8534a'], [/^nucleus-paraventricularis-hyp/, '#d9a65c'], [/^area-hypothalamica-anterior/, '#d3a792'], [/^nucleus-periventricularis-dorsalis/, '#a78497'], [/^nucleus-periventricularis/, '#c9b7bd'], [/^nucleus-arcuatus-hyp/, '#8d8550'], [/^nucleus-ventromedialis-hyp/, '#b4753f'], [/^nucleus-dorsomedialis-hyp/, '#d8c391'], [/^area-hypothalamica-lateralis/, '#a5887c'], [/^nucleus-tuberomammillaris/, '#6f7480'], [/^nucleus-posterior-hyp/, '#a58fae'], [/^corpus-mammillare/, '#94637f'], [/^adenohypophysis/, '#c47c66'], [/^neurohypophysis/, '#dcbc94'],
  // talamusul: o culoare pe grup, cu nuanțe apropiate înăuntrul lui; granițele dintre nuclei le arată linia
  [/^lamina-medullaris/, '#efe6d2'], [/^nucleus-anteroventralis/, '#6f8f96'], [/^nucleus-mediodorsalis.*medialis-[sd]$/, '#bd766b'], [/^nucleus-mediodorsalis/, '#c68478'], [/^nucleus-reuniens/, '#b0685f'], [/^nucleus-(centromedianus|parafascicularis)/, '#a8717f'], [/^nucleus-centralis/, '#9a6474'],
  [/^nucleus-ventralis-anterior/, '#cfa254'], [/^nucleus-ventralis-lateralis-pars-anterior/, '#c99a50'], [/^nucleus-ventralis-lateralis/, '#d2a75f'], [/^nucleus-ventralis-postero/, '#c08a48'], [/^nucleus-lateralis-(dorsalis|posterior)-thal/, '#d9bd84'], [/^nucleus-pulvinaris-medialis/, '#dcc08a'], [/^nucleus-pulvinaris/, '#d4b67c'], [/^nucleus-limitans/, '#c9aa70'], [/^corpus-geniculatum-lat/, '#8c9a6a'], [/^corpus-geniculatum-med/, '#a3a577'], [/^nucleus-reticularis-thal/, '#8796a0'],
  // hipocampul: cornul lui Ammon, girusul dințat, subiculul; amigdala: grupul bazolateral, centromedial, cortical
  [/^cornu-ammonis-regio-iv/, '#b7794f'], [/^cornu-ammonis-regio-ii/, '#c3875b'], [/^cornu-ammonis/, '#d09a6e'], [/^gyrus-dentatus/, '#9a5a50'], [/^(subiculum|presubiculum|parasubiculum)/, '#d8bd92'], [/^fimbria/, '#efe6d2'], [/^cauda-hippocampi/, '#c79373'], [/^area-transitionis-hippo/, '#ad7f7c'],
  // nucleii nervilor cranieni, ca în secțiunea măduvei: motor cu roșu, senzorial cu albastru, parasimpatic cu ocru
  [/^nucleus-nervi-oculomotorii/, '#d2453f'], [/^nucleus-nervi-trochlearis/, '#e8705c'], [/^nucleus-nervi-abducentis/, '#c0333a'], [/^nucleus-nervi-hypoglossi/, '#cf3f45'], [/^nucleus-motorius-nervi-trigemini/, '#dd5f48'], [/^nucleus-nervi-facialis/, '#b8402f'], [/^nucleus-ambiguus/, '#e2806a'], [/^nucleus-nervi-accessorii/, '#a93640'],
  [/^nucleus-accessorius-nervi-oculomotorii/, '#e9c163'], [/^nucleus-salivatorius-superior/, '#dba63a'], [/^nucleus-salivatorius-inferior/, '#f0d08a'], [/^nucleus-dorsalis-nervi-vagi/, '#cf9a34'],
  [/^nuclei-sensorii-nervi-trigemini/, '#4a86cc'], [/^nuclei-vestibulares/, '#6fb2e2'], [/^nucleus-cochlearis-anterior/, '#3f6fb4'], [/^nucleus-cochlearis-posterior/, '#8fc6ea'], [/^nucleus-tractus-solitarii/, '#58c0cf'],
  // ceilalți nuclei ai trunchiului: culoarea pe care o au în creier (substanța neagră, nucleul roșu, locus coeruleus albăstrui), releele senzoriale cu albastru
  [/^substantia-nigra/, '#574748'], [/^nucleus-ruber/, '#c9564a'], [/^area-tegmentalis-ventralis/, '#94607f'], [/^nucleus-olivaris-inferior/, '#d3a24e'], [/^nucleus-olivaris-superior/, '#5fa0c6'], [/^nucleus-raphes/, '#a57fb4'], [/^formatio-reticularis/, '#a9b5a2'], [/^locus-coeruleus/, '#4a66c0'], [/^colliculus-superior/, '#dcb088'], [/^colliculus-inferior/, '#c3906c'], [/^substantia-grisea-centralis/, '#c2a6b6'], [/^nucleus-gracilis/, '#4c8ccf'], [/^nucleus-cuneatus/, '#7db6e4'], [/^nuclei-pontis/, '#cc957a'], [/^nucleus-tegmentalis-pedunc/, '#86a064'], [/^nucleus-tegmentalis-laterod/, '#b3bd72'], [/^nuclei-parabrachiales/, '#dccb78'], [/^area-pretectalis/, '#8fb5ab'],
  [/^nucleus-amygdalae-lateralis/, '#b9716a'], [/^nucleus-amygdalae-basalis/, '#c5847a'], [/^nucleus-amygdalae-paralam/, '#a9625d'], [/^nucleus-amygdalae-(centralis|medialis)/, '#8f6b80'], [/^(nucleus-amygdalae-corticalis|area-transitionis-cortico|area-amygdaloidea)/, '#cdaa84']];
const amestec = (a, b, t) => '#' + new THREE.Color(a).lerp(new THREE.Color(b), t).getHexString();
/* Fibrele și fasciculele au câte o culoare proprie, pe familii: comisurale galben-portocaliu, de proiecție albastru-violet, de asociație verde, limbice roz, cerebeloase roșu-cărămiziu. */
const FIBRA = {calos: '#f0b13c', 'comisura-anterioara': '#d2602f', cingulum: '#b9e04f', fls: '#74c447', fornixul: '#f07aa0', corticostriate: '#a99cf2', 'radiatii-talamice': '#3f9fdc', corticopontine: '#7a52d8', dentatorubro: '#dc4a42'}, FASCICUL = [
  [/^fasciculus-arcuatus/, '#2c9a42'], [/^fasciculus-occipitofrontalis-inferior/, '#1f7f63'], [/^fasciculus-longitudinalis-inferior/, '#62d391'], [/^fasciculus-longitudinalis-medius/, '#a9cc90'], [/^fasciculus-uncinatus/, '#e3e65c'], [/^tractus-frontalis-obliquus/, '#8d9d2e'], [/^tractus-parietalis-obliquus/, '#c0c848'], [/^fasciculus-occipitalis-verticalis/, '#3fb8a0'], [/^capsula-extrema/, '#d9b98c'],
  [/^alveus/, '#dba6cb'], [/^stria-terminalis/, '#e0559a'], [/^tractus-mammillothalamicus/, '#c98a9c'], [/^fasciculus-medialis-telencephali/, '#c678d8'], [/^septum-pellucidum/, '#e8ccd2'], [/^commissura-fornicis/, '#f4a08c'], [/^commissura-posterior/, '#b07040'],
  [/^forceps-minor/, '#f7d873'], [/^radiatio-corporis-callosi/, '#eea436'], [/^tapetum/, '#b57440'], [/^forceps-major/, '#e27d2e'],
  [/^tractus-corticospinalis/, '#2b62e4'], [/^tractus-corticonuclearis/, '#7895f7'], [/^radiatio-optica/, '#37cdf2'], [/^radiatio-acustica/, '#1fa3a8'], [/^lemniscus-medialis/, '#14c4c0'], [/^ansa-lenticularis/, '#9c72e2'], [/^ansa-subthalamica/, '#c592f4'], [/^fasciculus-lenticularis/, '#5b4ab4'], [/^fasciculus-subthalamicus/, '#8466c6'], [/^tractus-reticularis/, '#86b4cc'], [/^capsula-interna/, '#6aa2e6'],
  [/^pedunculus-cerebellaris-inferior/, '#a83e62'], [/^pedunculus-cerebellaris-medius/, '#e59080'], [/^pedunculus-cerebellaris-superior/, '#93323c'], [/^fibrae-intracerebellares/, '#bd8f78'], [/^fibrae-vermis/, '#dcb8a4']];
function fibra(s) { // null dacă s nu este un fascicul
  if (!/^w[apck]$/.test(s.g)) return null; const u = unit(s), k = u ? 'fu' : 'fd'; if (s[k]) return s[k]; const b = s.ans && FIBRA[s.ans.k];
  return s[k] = u && b ? b : FASCICUL.find(a => a[0].test(s.id))?.[1] || (b ? amestec(b, s.c, .4) : amestec(TESUT[s.g], s.c, .5));
}
function natural(s) {
  const f = fibra(s.virt ? s.fata : s); if (f) return s.virt ? FIBRA[s.k] || f : f;
  const des = s.g === 'cbl' ? st.det.has('cerebel') : CORTEX.includes(s.g) ? desfacut(s) : s.ans && !unit(s) || s.tot && separat(s.g), k = des ? 'cd' : 'ct'; if (s[k]) return s[k];
  const h = des && DESFACUT.find(a => a[0].test(s.id)); if (h) return s.cd = h[1]; if (des && s.cs) return s.cd = amestec(TESUT[s.g], s.cs, .7); const b = ANUME.find(a => a[0].test(s.id))?.[1], t = CORTEX.includes(s.g) || b ? 0 : des ? SEPARATE[s.g] ?? .36 : URMA[s.g] ?? .12;
  return s[k] = b && !des ? b : TESUT[s.g] ? amestec(TESUT[s.g], s.ans && !des ? s.ans.c : s.c, t) : s.g === 'mw' ? amestec('#e8d8bd', s.c, URMA.mw) : s.c;
}
/* În secțiune, `st.sec.dif` deosebește ce este în profunzime: fiecare nucleu, comisură sau cavitate primește o culoare proprie, aleasă să difere de a vecinilor.
   Scoarța și substanța albă rămân în culoarea țesutului, iar nucleii trunchiului și ai cerebelului nu se mai pierd în întregul lor. */
const DISTINCT = [[/^nucleus-caudatus/, '#3f7fd0'], [/^putamen/, '#2fa58c'], [/^globus-pallidus-lateralis/, '#e0ad2e'], [/^globus-pallidus-medialis/, '#f4df8e'], [/^globus-pallidus/, '#e0ad2e'], [/^nucleus-accumbens/, '#78c8ee'], [/^claustrum/, '#b34fc0'], [/^nucleus-interstitialis-striae/, '#d8e05a'], [/^stria-diagonalis/, '#9b7a34'], [/^nuclei-cholinergici/, '#7e4fb0'], [/^nuclei-septales/, '#f0a6c8'],
  [/^thalamus/, '#e8893a'], [/^hypothalamus|^regio-hypothalamica/, '#d63f9a'], [/^hippocampus/, '#56b54c'], [/^corpus-amygdaloideum/, '#8a5fd6'], [/^nucleus-subthalamicus/, '#f5ec4a'], [/^zona-incerta/, '#5d8f3e'], [/^campi-perizonales/, '#d8c49a'], [/^lamina-terminalis/, '#c9a06f'], [/^substantia-grisea-periventricularis/, '#b0796a'], [/^habenula/, '#e34d4d'], [/^stria-medullaris/, '#f3e3b8'], [/^glandula-pinealis/, '#a7e07a'], [/^chiasma/, '#ecd968'], [/^(hypophysis|adenohypophysis)/, '#e07b56'], [/^neurohypophysis/, '#e8c08c'],
  [/^substantia-nigra/, '#4a4fb8'], [/^nucleus-ruber/, '#e5402f'], [/^area-tegmentalis-ventralis/, '#59c2c9'], [/^nucleus-tegmentalis-pedunc/, '#c9a0ea'], [/^colliculus-superior/, '#f0c75a'], [/^colliculus-inferior/, '#6fae5c'], [/^substantia-grisea-centralis/, '#c98bb4'], [/^area-pretectalis/, '#8fd0a8'], [/^nucleus-raphes-dorsalis/, '#f07f63'], [/^nucleus-raphes-medianus/, '#7f9bf0'], [/^nucleus-olivaris/, '#b862c8'], [/^nuclei-pontis/, '#d98f4e'], [/^formatio-reticularis/, '#7fb2a6'], [/^nuclei-parabrachiales/, '#e0c04a'], [/^nucleus-tegmentalis-laterodorsalis/, '#b28be6'],
  [/^nucleus-dentatus/, '#46a6e0'], [/^nuclei-interpositi/, '#f0b23c'], [/^nucleus-fastigii/, '#e25a8c'], [/^corpus-callosum/, '#f3c75e'], [/^fornix/, '#f07aa0'], [/^commissura-/, '#d9f0a0'], [/^ventriculus|^aqueductus/, '#6f93a8'], [/^plexus-choroideus/, '#c23f3a']];
const ADANC = new Set(['bg', 'am', 'hp', 'th', 'di', 'hy', 'bn', 'cn', 'cbn', 've', 'wc']);
const difera = () => !!st.sec.ax && st.sec.ax !== 'c' && st.sec.et && st.sec.dif;
/* Masa albă se împarte pe secțiune în capsule, coroana radiată, fascicule. Substanța albă de sub girusuri (`LOBARA`) rămâne crem, ca să se vadă ce este profund. */
const LOBARA = /^substantia-alba-(lobi|insulae|basalis)/, difAlba = () => difera() && st.sec.alba, inMasa = s => s.g === 'wm' && !!s.tot;
function distinct(s) {
  if (inMasa(s)) return difAlba() && !LOBARA.test(s.id) ? s.cAlb ||= amestec(s.c, '#fbf3e2', .18) : null; if (s.virt && s.k === 'fornixul') return FIBRA.fornixul;
  if (!ADANC.has(s.g) || s.ln) return null; const des = s.tot && separat(s.g), k = des ? 'cx' : 'cf'; if (s[k]) return s[k];
  return s[k] = s.g === 'cn' ? DESFACUT.find(a => a[0].test(s.id))?.[1] || s.c : des ? amestec(TESUT[s.g], s.c, .75) : DISTINCT.find(a => a[0].test(s.id))?.[1] || DISTINCT.find(a => s.tot && a[0].test(s.tot.id))?.[1] || s.c;
}
const inFelie = s => inMasa(s) ? st.sel === s.tot || !difAlba() ? inIntreg(s) : /^corpus-callosum/.test(s.id) ? S.get('corpus-callosum') : s : s.g === 'hy' && s.asc && s.id !== 'hypothalamus' && !separat('hy') ? S.get('hypothalamus-' + s.s) || s : difera() && s.ans && st.sel !== s.ans && (s.ans.ad?.includes(s.g) || /^(pallidum|cbn)$/.test(s.ans.k)) ? s : inIntreg(s); // ce structură arată secțiunea în locul lui s
/* `st.cv`: culorile proprii unei vederi. Sistemul limbic, de exemplu, arată țesuturi, nu culorile fibrelor. */
const culVedere = s => st.cv.find(a => a[0].test(s.id))?.[1];
/* Cristalinul se vede negru doar prin pupilă; fără iris în față își arată culoarea lui, galben-pal. */
const faraIris = s => /^lens-/.test(s.id) && !S.get('iris-' + s.s).m?.visible;
const culoare = s => faraIris(s) ? '#e8dfc2' : st.nat && st.cv && culVedere(s) || (st.nat ? difera() && distinct(s) || natural(s) : desfacut(s) ? s.cs : unit(s) ? s.ans.c : girus(s).c);
function matFibre(c) {
  const m = new THREE.ShaderMaterial({clipping: true, uniforms: {cul: {value: new THREE.Color(c)}, op: {value: 1}, em: {value: 0}},
    vertexShader: `attribute vec4 tan; varying vec3 vT; varying float vW;\n#include <clipping_planes_pars_vertex>\nvoid main(){ vT=normalMatrix*tan.xyz; vW=tan.w; vec4 mvPosition=modelViewMatrix*vec4(position,1.); gl_Position=projectionMatrix*mvPosition;\n#include <clipping_planes_vertex>\n}`,
    fragmentShader: `uniform vec3 cul; uniform float op,em; varying vec3 vT; varying float vW;\n#include <clipping_planes_pars_fragment>\nvoid main(){\n#include <clipping_planes_fragment>\n vec3 t=normalize(vT); float d=dot(t,normalize(vec3(-.35,.55,.75))); float l=sqrt(max(0.,1.-d*d)); vec3 c=cul*(.28+.95*pow(l,3.))*(.72+.5*vW)+vec3(.25)*pow(l,24.); c=mix(c,vec3(.17,.78,.65)*(.5+.7*l),em); gl_FragColor=vec4(c,op);\n#include <colorspace_fragment>\n}`});
  return m;
}

/* ---------- vizibilitate ---------- */
const PROFUNDE = ['bg', 'am', 'hp', 'th', 'di', 've'], transversala = () => st.sec.ax === 'y' || st.sec.ax === 'z'; // pe o secțiune coronală sau axială printr-o singură emisferă, nucleii celeilalte ar pluti în gol
const emisfera = s => !CORTEX.includes(s.g) && !(transversala() && PROFUNDE.includes(s.g)) || st.emi.includes(s.s);
const inVedere = s => s.virt ? s.parti.some(inVedere) : st.gr.has(s.g) && !st.ascunse.has(s.id) && emisfera(s);
const vizibil = s => st.iso && st.iso.has(s.id) || inVedere(s);
const VAL = [[/^cornea/, .22], [/^nucleus-reticularis-thalami/, .32], [/^claustrum/, .3], [/^ventriculus-(lateralis|tertius|quartus)/, .55]]; // învelișurile care ar ascunde ce este sub ele: irisul, nucleii talamici, putamenul, pereții ventriculilor
const opac = s => s.virt ? Math.max(...s.parti.map(opac)) : st.ops.get(s.id) ?? st.op[s.g] ?? (s.val ??= VAL.find(v => v[0].test(s.id))?.[1] ?? 1);
/* Arată sau ascunde o listă de structuri. Ce ascunde utilizatorul este ținut minte, ca să poată fi readus. */
function arata(list) {
  list = cuParti(list);
  for (const g of new Set(list.map(s => s.g))) if (!st.gr.has(g)) { st.gr.add(g); GR[g].forEach(s => st.ascunse.add(s.id)); }
  list.forEach(s => { st.ascunse.delete(s.id); st.scoase.delete(s.id); if (opac(s) < .3) st.ops.set(s.id, 1); }); if (list.length && !list.some(emisfera)) st.emi = 'sd';
}
/* O parte ascunsă rămâne ascunsă doar dacă întregul din care face parte stă desfăcut. `parteDin` dă întregul, `st.desfC` ține minte ce s-a desfăcut numai pentru asta. */
const parteDin = s => s.virt ? null : s.tot ? s.g : s.ans?.ad?.includes(s.g) ? s.ans.k : null;
function desfacePentru(v) {
  const V = new Set(v); for (const k of new Set(v.map(parteDin))) if (k && !st.det.has(k) && ['s', 'd', ''].some(l => { const p = LISTA.filter(s => (!l || s.s === l) && parteDin(s) === k); return p.some(s => V.has(s) && (s.s || '') === l) && !p.every(s => V.has(s)); })) { st.det.add(k); st.desfC.add(k); }
}
function ascunde(list) {
  const v = cuParti(list).filter(inVedere); if (!v.length) return; desfacePentru(v); v.forEach(s => { st.ascunse.add(s.id); st.scoase.add(s.id); st.iso?.delete(s.id); }); st.pasi.push(v); if (st.iso && ![...st.iso].some(i => !S.get(i).virt)) izoleaza(null);
  if (st.sel && !inVedere(st.sel)) { st.sel = null; fisa(); } dupaSchimbare();
}
function dupaSchimbare() { bara(); arbore(); aplica(); }
function readu(tot) { const l = tot ? [...st.scoase].map(i => S.get(i)) : st.pasi.pop() || []; const ultim = new Set(l); for (const k of st.desfC) if (![...st.scoase].some(i => parteDin(S.get(i)) === k && !ultim.has(S.get(i)))) { st.det.delete(k); st.desfC.delete(k); } if (tot) { st.pasi = []; if (st.iso) izoleaza(null); } arata(l); dupaSchimbare(); fisa(); }
function bara() {
  st.pasi = st.pasi.map(p => p.filter(s => st.scoase.has(s.id))).filter(p => p.length); const n = [...st.scoase].filter(i => exista(S.get(i))).length; $('asc-bara').hidden = !n; $('asc-t').textContent = n + (n === 1 ? ' ascunsă' : ' ascunse'); $('b-inapoi').hidden = st.pasi.length < 2;
}
/* Conturul unui girus arătat ca întreg: granițele dintre propriile lui părți nu se mai desenează. Părțile vin din aceeași suprafață, deci punctele comune au aceleași coordonate. */
function conturGirus(s, intreg) {
  const g = s.m.geometry; if (!g.attributes.lim || !intreg && !s.limP) return;
  if (!s.limP) {
    if (s.gir.parti.some(x => !x.m)) return; const D = .1, cheie = (x, y, z) => x * 73856093 ^ y * 19349663 ^ z * 83492791, H = new Map();
    s.gir.parti.forEach(x => { const P = x.m.geometry.attributes.position.array, L = (x.limP || x.m.geometry.attributes.lim).array; for (let i = 0; i < L.length; i++) if (L[i]) { const k = cheie(...[0, 1, 2].map(c => Math.floor(P[i * 3 + c] / D))); H.has(k) ? H.get(k).push(x, i) : H.set(k, [x, i]); } });
    s.gir.parti.forEach(x => {
      const e = x.m.geometry, P = e.attributes.position.array, L = (x.limP = e.attributes.lim).array, com = new Uint8Array(L.length), I = e.index.array;
      for (let i = 0; i < L.length; i++) if (L[i]) { const p = [P[i * 3], P[i * 3 + 1], P[i * 3 + 2]], q = p.map(v => Math.floor(v / D)); cauta: for (let a = -1; a < 2; a++) for (let b = -1; b < 2; b++) for (let c = -1; c < 2; c++) { const l = H.get(cheie(q[0] + a, q[1] + b, q[2] + c)) || []; for (let j = 0; j < l.length; j += 2) if (l[j] !== x) { const Q = l[j].m.geometry.attributes.position.array, n = l[j + 1] * 3; if (Math.abs(Q[n] - p[0]) + Math.abs(Q[n + 1] - p[1]) + Math.abs(Q[n + 2] - p[2]) < .02) { com[i] = 1; break cauta; } } } }
      const N = new Uint8Array(L.length); for (let i = 0; i < L.length; i++) N[i] = L[i] && !com[i] ? 1 : 0;
      for (let i = 0; i < I.length; i += 3) for (let k = 0; k < 3; k++) { const a = I[i + k], b = I[i + (k + 1) % 3]; if (com[a] && L[b] && !com[b]) N[a] = 1; if (com[b] && L[a] && !com[a]) N[b] = 1; } // capetele, unde se întâlnesc trei arii, rămân pe contur
      x.limE = new THREE.BufferAttribute(N, 1);
    });
  }
  const l = intreg ? s.limE : s.limP; if (g.attributes.lim !== l) g.setAttribute('lim', l);
}
const ales = s => st.sel === s || s.g === 'cbl' && st.sel?.g === 'cbl' && st.sel.la === s.la || !!s.ans && st.sel === s.ans && unit(s) || !!s.gir && st.sel === s.gir && !desfacut(s);
function aplica() {
  for (const g of st.gr) for (const f of FIS[g] || []) if (!fisiere.has(f) && (!PARTI_G[f] || PARTI_G[f].some(separat) || st.iso && [...st.iso].some(i => S.get(i)?.f === f))) aduce(f); // părțile masei albe și nucleii mici se aduc doar la cerere
  const taie = st.sec.ax && (st.sec.ax === 'c' || st.sec.taiat === st.sec.ax) ? [plan] : null; // cât se încarcă imaginea, modelul rămâne întreg
  for (const s of LISTA) {
    const m = s.m; if (!m) continue; m.visible = vizibil(s) && (exista(s) || s.g === 'wm' && !!s.parti && !s.parti[0].m);
    if (!m.visible) continue;
    let o = opac(s); const fant = st.iso && !st.iso.has(s.id); if (fant) o = Math.min(o, m.isLine ? .025 : .06); else if (st.iso) o = 1;
    if (st.sel && st.sel !== s && INTREG[s.g] && st.sel.g === s.g && st.sel.tot && o > .5) o = inMasa(s) && LOBARA.test(s.id) ? .09 : .42;
    const sel = ales(s), inNod = !sel && st.nod && st.nod.set.has(s.id), M = m.material, tr = o < .995;
    const pr = !!st.iso && !fant && !tr; // piesa izolată se desenează după umbrele din jur, ca acestea să nu treacă peste ea
    if (M.userData.tr !== tr || M.transparent !== (tr || pr)) { M.userData.tr = tr; M.transparent = tr || pr; M.forceSinglePass = pr; M.side = tr ? THREE.FrontSide : THREE.DoubleSide; M.needsUpdate = true; } M.depthWrite = !tr || o > .6; m.renderOrder = pr ? 7 : tr ? 5 : 0;
    if (s.gir) conturGirus(s, !desfacut(s)); if (s.g === 'nc') scurteaza(s, st.scurt && !sel && !st.iso ? st.scurt : 0);
    if (M.uniforms) { M.uniforms.cul.value.set(culoare(s)); M.uniforms.op.value = o; M.uniforms.em.value = sel ? .85 : inNod ? .3 : 0; } else { M.color.set(sel ? '#74e6d3' : culoare(s)); M.opacity = o; M.emissive.set(sel || inNod ? '#1f9c86' : '#000000'); M.emissiveIntensity = sel ? .75 : inNod ? .22 : 0; }
    const cl = taie; if (M.clippingPlanes !== cl) { const sch = !M.clippingPlanes !== !cl; M.clippingPlanes = cl; if (sch) M.needsUpdate = true; }
    s._o = o;
  }
  /* „Fereastra”: imaginea se desenează prima, iar structurile din spatele ei apar peste ea, ca într-o jumătate de encefal privită din linia mediană */
  if (felie && felie.emi !== st.emi && AXE[st.sec.taiat]) aseaza(st.sec.taiat, st.sec.vt);
  if (felie) { const f = inFereastra(); felie.renderOrder = f ? -1 : 0; felie.material.depthWrite = !f; }
  aplicaTaieturi(taie, ales);
  vopsesteFelie();
  /* structura aleasă se vede și prin ce o acoperă, ca să găsești un șanț adânc sau un nucleu mic */
  const am = st.sel?.gir && st.sel.virt && !separat(st.sel.k) ? st.sel.parti : st.sel ? [st.sel] : [];
  raze.forEach((r, i) => { const m = am[i]?.m; r.visible = !!(m && m.isMesh && m.visible); if (r.visible) { r.geometry = m.geometry; r.matrix.copy(m.matrix); r.matrixWorldNeedsUpdate = true; r.material.clippingPlanes = m.material.clippingPlanes; } });
  LIMITE.value = st.limite ? 1 : 0; contor(); aplicaMaduva(); alegeEtichete(); redeseneaza();
}
/* În vederea nervilor cranieni, fiecare nerv se desenează doar până la `mm` de suprafața trunchiului, ca într-o preparație anatomică: ramurile din orbită, față și gât nu mai trec prin fața emergențelor.
   Nervul ales sau izolat apare întreg. */
let PCT_TR = null;
function scurteaza(s, mm) {
  if ((s.scurt || 0) === mm) return; if (!mm) { s.m.geometry = s.geo; s.scurt = 0; return; }
  const g = s.geo ??= s.m.geometry; if (!g.index) return; if (s.geoS) { s.m.geometry = s.geoS; s.scurt = mm; return; }
  const tr = ['mesencephalon', 'pons', 'medulla-oblongata'].map(i => S.get(i)?.m); if (tr.some(m => !m)) return; // se încearcă din nou când se încarcă trunchiul
  if (!PCT_TR) { const v = new Map(); tr.forEach(m => { const P = m.geometry.attributes.position.array; for (let i = 0; i < P.length; i += 3) v.set([P[i], P[i + 1], P[i + 2]].map(x => Math.round(x / 2.5)).join(), [P[i], P[i + 1], P[i + 2]]); }); PCT_TR = [...v.values()]; }
  const P = g.attributes.position.array, I = g.index.array, n = P.length / 3, D = new Float32Array(n), L = (/^(nervus-(opticus|trigeminus)|tractus-opticus)/.test(s.id) ? 1.75 : 1) * mm;
  for (let i = 0; i < n; i++) { const x = P[i * 3], y = P[i * 3 + 1], z = P[i * 3 + 2]; let m = 1e9; for (const q of PCT_TR) { const d = (q[0] - x) ** 2 + (q[1] - y) ** 2 + (q[2] - z) ** 2; if (d < m) m = d; } D[i] = Math.sqrt(m) - L; }
  /* triunghiurile de pe margine se taie exact la distanța cerută, iar capătul se închide cu o față plană */
  const J = [], nou = [], pus = new Map(), mar = [], pe = (a, b) => { if (a > b) [a, b] = [b, a]; const k = a * n + b; if (!pus.has(k)) { pus.set(k, n + nou.length); nou.push([a, b, D[a] / (D[a] - D[b])]); } return pus.get(k); };
  for (let i = 0; i < I.length; i += 3) {
    const t = [I[i], I[i + 1], I[i + 2]], c = t.filter(a => D[a] < 0).length; if (!c) continue; if (c === 3) { J.push(...t); continue; }
    let k = t.findIndex(a => D[a] < 0 === (c === 1)); const a = t[k], b = t[(k + 1) % 3], d = t[(k + 2) % 3], p = pe(a, b), q = pe(a, d); if (c === 1) { J.push(a, p, q); mar.push([p, q]); } else { J.push(b, d, p, d, q, p); mar.push([q, p]); }
  }
  const loc = v => { const [a, b, t] = nou[v - n]; return [0, 1, 2].map(k => P[a * 3 + k] + t * (P[b * 3 + k] - P[a * 3 + k])); }, chei = new Map(), tata = [], rad = a => { while (tata[a] !== a) a = tata[a] = tata[tata[a]]; return a; }, nod = v => { const k = loc(v).map(x => Math.round(x * 50)).join(); if (!chei.has(k)) { chei.set(k, tata.length); tata.push(tata.length); } return chei.get(k); };
  const seg = mar.map(([a, b]) => [a, b, nod(a), nod(b)]); seg.forEach(q => { tata[rad(q[2])] = rad(q[3]); }); const bucle = new Map(); seg.forEach(q => { const r = rad(q[2]); bucle.has(r) || bucle.set(r, []); bucle.get(r).push(q); });
  const plus = []; // vârfurile fețelor de capăt: [punct, normală, vârful de la care iau restul]
  for (const b of bucle.values()) { const Q = b.map(([a, d]) => [loc(a), loc(d), a]), c = [0, 1, 2].map(k => Q.reduce((x, q) => x + q[0][k] + q[1][k], 0) / 2 / Q.length), N = [0, 0, 0]; for (const [u, v] of Q) { const e = v.map((x, k) => x - c[k]), f = u.map((x, k) => x - c[k]); N[0] += e[1] * f[2] - e[2] * f[1]; N[1] += e[2] * f[0] - e[0] * f[2]; N[2] += e[0] * f[1] - e[1] * f[0]; } const l = Math.hypot(...N) || 1, nn = N.map(x => x / l), o = n + nou.length + plus.length; plus.push([c, nn, Q[0][2]]); Q.forEach(([u, v, a], i) => { plus.push([u, nn, a], [v, nn, a]); J.push(o, o + 2 + 2 * i, o + 1 + 2 * i); }); }
  const h = new THREE.BufferGeometry(), M = n + nou.length + plus.length;
  for (const [nume, a] of Object.entries(g.attributes)) {
    const w = a.itemSize, A = a.array, B = new A.constructor(M * w), it = !(A instanceof Float32Array), nr = nume === 'normal' && it ? 127 : 1; B.set(A);
    nou.forEach(([p, q, t], i) => { for (let k = 0; k < w; k++) { const x = A[p * w + k] + t * (A[q * w + k] - A[p * w + k]); B[(n + i) * w + k] = it ? Math.round(x) : x; } });
    plus.forEach(([c, nn, v], i) => { for (let k = 0; k < w; k++) B[(n + nou.length + i) * w + k] = nume === 'position' ? c[k] : nume === 'normal' ? nn[k] * nr : B[v * w + k]; }); h.setAttribute(nume, new THREE.BufferAttribute(B, w, a.normalized));
  }
  h.setIndex(new THREE.BufferAttribute(M > 65535 ? new Uint32Array(J) : new Uint16Array(J), 1)); h.boundingBox = g.boundingBox; h.boundingSphere = g.boundingSphere; s.geoS = h; s.m.geometry = h; s.scurt = mm;
}
const raze = Array.from({length: 6}, () => new THREE.Mesh(new THREE.BufferGeometry(), new THREE.MeshBasicMaterial({color: '#74e6d3', transparent: true, opacity: .34, depthWrite: false, depthFunc: THREE.GreaterDepth, side: THREE.FrontSide})));
raze.forEach(r => { r.matrixAutoUpdate = false; r.renderOrder = 60; r.visible = false; r.frustumCulled = false; scena.add(r); });
let FIS = {};

/* ---------- secțiunea prin măduvă ----------
   data/maduva-sectiuni.json are, pentru 158 de niveluri, contururile dintr-o jumătate de măduvă (0,01 mm; x lateral, y anterior).
   Fața tăiată se desenează pe un canvas, iar corpul de sub ea se construiește din aceleași niveluri, cu culoarea tractului de la suprafață. */
const TRACT = {0: 'fasciculus-gracilis', 2: 'fasciculus-cuneatus', 4: 'tractus-corticospinalis-lateralis', 6: 'tractus-spinocerebellaris-anterior', 8: 'tractus-rubrospinalis', 10: 'tractus-reticulospinalis-lateralis', 12: 'lemniscus-spinalis', 14: 'tractus-spinoolivaris', 16: 'tractus-reticulospinalis-ventrolateralis', 18: 'tractus-vestibulospinalis-lateralis', 20: 'tractus-reticulospinalis-ventralis', 22: 'tractus-corticospinalis-anterior', 24: 'tractus-tectospinalis', 26: 'tractus-reticulospinalis-medialis', 28: 'fasciculus-longitudinalis-medialis', L: 'tractus-posterolateralis', P: 'tractus-spinocerebellaris-posterior'};
const SENZORIAL = new Set(['0', '2', '6', '12', '14', 'L', 'P']), CORNURI = ['cornu-anterius-medullae-spinalis', 'zona-intermedia-medullae-spinalis', 'cornu-posterius-medullae-spinalis'];
const NUMET = {0: 'Fascicul gracilis', 2: 'Fascicul cuneat', 4: 'Corticospinal lateral', 6: 'Spinocerebelos anterior', 8: 'Rubrospinal', 10: 'Reticulospinal lateral', 12: 'Spinotalamic (lemnisc spinal)', 14: 'Spino-olivar', 16: 'Reticulospinal ventrolateral', 18: 'Vestibulospinal lateral', 20: 'Reticulospinal ventral', 22: 'Corticospinal anterior', 24: 'Tectospinal', 26: 'Reticulospinal medial', 28: 'Longitudinal medial', L: 'Dorsolateral (Lissauer)', P: 'Spinocerebelos posterior'};
const MAD = {niv: null, p: null, i: -1, fata: null, corp: null, cheie: ''}, MM_L = 17, MM_H = 13, PXMM = 120;
const semne = () => { const e = cam.matrixWorld.elements, m = MAD.fata.matrix.elements; return [e[0] >= 0 ? 1 : -1, e[4] * m[4] + e[5] * m[5] + e[6] * m[6] >= 0 ? 1 : -1]; }; // cum stă fața tăiată pe ecran: literele și numele se întorc după privitor
const inMaduva = () => st.sec.ax === 'c' && !!MAD.niv;
function incarcaMaduva() {
  return MAD.p ??= fetch('data/maduva-sectiuni.json' + VER).then(r => { if (!r.ok) throw new Error(r.status); return r.json(); }).then(j => {
    MAD.niv = j; const cv2 = document.createElement('canvas'); cv2.width = MM_L * PXMM; cv2.height = MM_H * PXMM; const t = new THREE.CanvasTexture(cv2); t.colorSpace = THREE.SRGBColorSpace; t.anisotropy = 8;
    MAD.fata = new THREE.Mesh(new THREE.PlaneGeometry(MM_L, MM_H), new THREE.MeshBasicMaterial({map: t, transparent: true, alphaTest: .02, side: THREE.DoubleSide})); MAD.fata.matrixAutoUpdate = false; MAD.fata.renderOrder = 4;
    const n = j[0].w.length - 1, K = 2 * n, P = new Float32Array(j.length * K * 3), I = []; MAD.eti = [];
    j.forEach((r, a) => { const {p, t: tg} = axaLa(r.y), et = r.w[n]; for (let k = 0; k < K; k++) { const h = k < n ? k : K - 1 - k, [x, y] = r.w[h], o = (a * K + k) * 3; P[o] = (k < n ? 1 : -1) * x / 100; P[o + 1] = p.y - tg.z * y / 100; P[o + 2] = p.z + tg.y * y / 100; MAD.eti.push([et[h], k < n ? 's' : 'd', h === 0 || h === n - 1]); const q = (k + 1) % K; if (a) I.push((a - 1) * K + k, a * K + k, a * K + q, (a - 1) * K + k, a * K + q, (a - 1) * K + q); } });
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(P.length), 3)); g.setIndex(I); g.computeVertexNormals();
    MAD.corp = new THREE.Mesh(g, new THREE.MeshLambertMaterial({vertexColors: true, side: THREE.DoubleSide, clippingPlanes: [plan], emissive: '#ffffff', emissiveIntensity: .07})); MAD.corp.frustumCulled = false;
    MAD.fata.visible = MAD.corp.visible = false; scena.add(MAD.fata, MAD.corp); sectiune();
  }).catch(e => { console.error(e); MAD.p = null; anunta('Nu am putut încărca secțiunea măduvei. Încearcă din nou.'); });
}
const tractul = (k, l) => S.get(TRACT[k] + '-' + l), opT = s => !s || !inVedere(s) ? 0 : st.iso && !st.iso.has(s.id) ? .16 : 1;
function contur(x, p, m) { const k = PXMM / 100; x.beginPath(); for (let i = 0; i < p.length; i += 2) x[i ? 'lineTo' : 'moveTo'](MM_L * PXMM / 2 + m * p[i] * k, MM_H * PXMM / 2 - p[i + 1] * k); x.closePath(); }
function linie(x, p, m, inchis) { // conturul, fără bucățile lipite de linia mediană
  const k = PXMM / 100, n = p.length / 2; x.beginPath(); let sus = true; for (let i = 0; i < n + (inchis ? 1 : 0); i++) { const a = i % n * 2, b = ((i - 1 + n) % n) * 2, X = MM_L * PXMM / 2 + m * p[a] * k, Y = MM_H * PXMM / 2 - p[a + 1] * k; if (sus || inchis && p[a] <= 2 && p[b] <= 2) x.moveTo(X, Y); else x.lineTo(X, Y); sus = false; } x.stroke();
}
function deseneazaFata() {
  const r = MAD.niv[MAD.i], sg = semne(), ch = [MAD.i, sg.join(), st.sel?.id, st.iso && [...st.iso].join(), Object.keys(r.t).map(k => 'sd'.split('').map(l => opT(tractul(k, l))).join()).join(), CORNURI.map(c => opT(S.get(c + '-s')) + ',' + opT(S.get(c + '-d'))).join()].join('|'); if (ch === MAD.cheie) return; MAD.cheie = ch;
  const t = MAD.fata.material.map, x = t.image.getContext('2d'), W = t.image.width, H = t.image.height, k = PXMM / 100, NEGRU = '#141822'; x.clearRect(0, 0, W, H); x.lineJoin = x.lineCap = 'round';
  const alb = x.createRadialGradient(W / 2, H / 2, 40, W / 2, H / 2, W * .42); alb.addColorStop(0, '#f6f2f4'); alb.addColorStop(1, '#dcd5de');
  for (const [m, l] of [[1, 's'], [-1, 'd']]) {
    contur(x, r.c, m); x.fillStyle = alb; x.fill(); x.lineWidth = 2; x.strokeStyle = alb; linie(x, [0, r.sp[1], 0, r.sp[0]], m);
    for (const q in r.t) { const s = tractul(q, l), o = opT(s); if (!o) continue; for (const p of r.t[q]) { contur(x, p, m); x.globalAlpha = o; x.fillStyle = st.sel === s ? '#74e6d3' : s.c; x.fill(); x.lineWidth = 3; x.strokeStyle = NEGRU; linie(x, p, m, true); } x.globalAlpha = 1; }
    const g = x.createLinearGradient(0, H / 2 - 420, 0, H / 2 + 420); g.addColorStop(0, '#a9a5ad'); g.addColorStop(1, '#77737d'); contur(x, r.g, m); x.fillStyle = g; x.fill();
    r.gz.forEach((p, i) => { if (p.length && st.sel === S.get(CORNURI[i] + '-' + l)) { x.save(); contur(x, r.g, m); x.clip(); contur(x, p, m); x.fillStyle = '#74e6d3'; x.fill(); x.restore(); } });
    if (r.i.length) { contur(x, r.i, m); x.fillStyle = st.sel?.id === 'nucleus-intermediolateralis-' + l ? '#74e6d3' : '#5f5b66'; x.fill(); }
    x.lineWidth = 5; x.strokeStyle = NEGRU; linie(x, r.g, m, true); x.lineWidth = 7; linie(x, r.c, m, true);
    x.lineWidth = 2; x.strokeStyle = '#0b1c36b0'; r.lin.forEach(p => linie(x, p, m));
  }
  x.lineWidth = 3; x.strokeStyle = NEGRU; linie(x, [0, r.sp[1], 0, r.sp[0]], 1); x.beginPath(); x.arc(W / 2, H / 2 - r.cc[0] * k, r.cc[1] * k, 0, 7); x.fillStyle = '#f6f2f4'; x.fill(); x.stroke();
  x.fillStyle = '#fff'; x.textAlign = 'center'; x.textBaseline = 'middle'; for (const [a, X, Y, d] of r.lit) for (const m of [1, -1]) { const c = Math.min(58, Math.max(20, d * 1.55 * k)); x.font = `600 ${c}px "IBM Plex Sans",sans-serif`; x.setTransform(sg[0], 0, 0, sg[1], W / 2 + m * X * k, H / 2 - Y * k); x.fillText(a, 0, 2); } x.setTransform(1, 0, 0, 1, 0, 0);
  t.needsUpdate = true;
  const C = MAD.corp.geometry.attributes.color, c = new THREE.Color(), pal = new THREE.Color('#e2dbe3'), f = !!st.iso; MAD.eti.forEach(([q, l, med], i) => { const s = q === '' ? null : tractul(q, l); c.copy(pal); if (s && opT(s)) st.sel === s ? c.set('#74e6d3') : c.lerp(new THREE.Color(s.c), .62); if (med) c.multiplyScalar(.55); C.setXYZ(i, c.r, c.g, c.b); }); C.needsUpdate = true;
  const M = MAD.corp.material; if (M.transparent !== f) { M.transparent = f; M.needsUpdate = true; } M.opacity = f ? .16 : 1; M.depthWrite = !f;
}
function aplicaMaduva() { // în secțiune, tractele și coarnele se văd pe față; ca piese 3D rămân doar cele izolate
  const da = inMaduva() && ['mw', 'mg', 'ms'].some(g => st.gr.has(g)); if (MAD.fata) MAD.fata.visible = MAD.corp.visible = da; if (!da) return;
  for (const s of LISTA) if (s.m && (s.g === 'mw' || s.g === 'mg' || s.g === 'ms' || s.id === 'canalis-centralis') && !(st.iso && st.iso.has(s.id))) s.m.visible = false;
  deseneazaFata();
}
const dentro = (p, x, y) => { let c = false; for (let i = 0, j = p.length - 2; i < p.length; j = i, i += 2) if (p[i + 1] > y !== p[j + 1] > y && x < (p[j] - p[i]) * (y - p[i + 1]) / (p[j + 1] - p[i + 1]) + p[i]) c = !c; return c; };
function subMaduva(ray) { // undefined = raza nu atinge măduva; null = măduvă fără structură numită
  const q = ray.intersectPlane(plan, new THREE.Vector3()); if (q) {
    const r = MAD.niv[MAD.i], l = q.clone().applyMatrix4(MAD.fata.matrix.clone().invert()), x = Math.abs(l.x) * 100, y = l.y * 100, lat = l.x > 0 ? '-s' : '-d';
    if (dentro(r.c, x, y)) { if (r.i.length && dentro(r.i, x, y)) return S.get('nucleus-intermediolateralis' + lat); if (dentro(r.g, x, y)) { const i = r.gz.findIndex(p => p.length && dentro(p, x, y)); return i < 0 ? null : S.get(CORNURI[i] + lat); } for (const k in r.t) if (r.t[k].some(p => dentro(p, x, y))) return S.get(TRACT[k] + lat); return null; }
  }
  const h = raza.intersectObject(MAD.corp, false).find(i => plan.distanceToPoint(i.point) >= -.01); if (h && !st.iso) { const [k, l] = MAD.eti[h.face.a]; return k === '' ? null : tractul(k, l); }
}
function eticheteMaduva() { // motor în stânga ecranului, senzorial în dreapta
  const r = MAD.niv[MAD.i], sens = semne()[0], o = []; for (const k in r.t) { const sen = SENZORIAL.has(k), dr = sen ? sens : -sens, s = tractul(k, dr > 0 ? 's' : 'd'); if (!s || !opT(s) || opT(s) < 1) continue; const p = r.t[k][0]; let x = 0, y = 0, A = 0; for (let i = 0, j = p.length - 2; i < p.length; j = i, i += 2) { const c = p[j] * p[i + 1] - p[i] * p[j + 1]; A += c; x += (p[j] + p[i]) * c; y += (p[j + 1] + p[i + 1]) * c; } o.push({s, k, sen, p: new THREE.Vector3(dr * x / A / 300, y / A / 300, 0).applyMatrix4(MAD.fata.matrix)}); } return o;
}

/* ---------- secțiuni ---------- */
let felie = null, FU = null, felieP = null, etichete = null, IRM = null;
const LIM = {x: [-72, 72], y: [-108, 76], z: [-76, 82]}, CUTIE = [[-72, 72], [-108, 77], [-70, 83]], AXE = {x: [1, 2], y: [0, 2], z: [0, 1]};
const tex3 = (d, n, tip) => { const t = new THREE.Data3DTexture(d, ...n); if (tip) { t.format = THREE.RedIntegerFormat; t.type = THREE.UnsignedShortType; t.internalFormat = 'R16UI'; t.minFilter = t.magFilter = THREE.NearestFilter; } else { t.format = THREE.RedFormat; t.minFilter = t.magFilter = THREE.LinearFilter; } t.unpackAlignment = 1; t.needsUpdate = true; return t; };
const tex2 = (d, w, h) => { const t = new THREE.DataTexture(d, w, h, THREE.RedIntegerFormat, THREE.UnsignedShortType); t.internalFormat = 'R16UI'; t.unpackAlignment = 1; t.needsUpdate = true; return t; };
/* Planul secțiunii. Cât se mișcă cursorul arată volumul de 0,5 mm (vol), iar când se oprește, imaginea de 0,1 mm a acelui milimetru (fin). */
const NLUT = 2048, REM = new Uint16Array(NLUT); let remT = null; // REM: ce structură se arată pentru fiecare etichetă (nucleul sau întregul lui)
function faFelie() {
  remT = tex2(REM, NLUT, 1);
  const lut = new Uint8Array(NLUT * 4);
  const l = new THREE.DataTexture(lut, NLUT, 1); l.needsUpdate = true; const v3 = () => ({value: new THREE.Vector3()});
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(12), 3)); g.setIndex([0, 1, 2, 0, 2, 3]);
  felie = new THREE.Mesh(g, new THREE.ShaderMaterial({glslVersion: THREE.GLSL3, side: THREE.DoubleSide, uniforms: {irm: {value: tex3(new Uint8Array(1), [1, 1, 1])}, eti: {value: tex3(new Uint16Array(1), [1, 1, 1], 1)}, lut: {value: l}, rem: {value: remT}, org: v3(), dim: {value: new THREE.Vector3(1, 1, 1)}, pas: {value: 1}, vol: {value: 0}, fin: {value: 0}, fi: {value: null}, fe: {value: tex2(new Uint16Array(1), 1, 1)}, fa: v3(), fb: v3(), f0: {value: new THREE.Vector2()}, et: {value: 1}, gri: {value: 1}, ton: {value: new THREE.Vector3(1, .97, .95)}, sel: {value: 0}},
    vertexShader: 'out vec3 p; void main(){ p=position; gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.); }',
    fragmentShader: `precision highp float; precision highp sampler3D; precision highp usampler3D; precision highp usampler2D; uniform sampler3D irm; uniform usampler3D eti; uniform sampler2D lut,fi; uniform usampler2D fe,rem; uniform vec3 org,dim,fa,fb; uniform vec2 f0; uniform float et,gri,sel,pas,vol,fin; uniform vec3 ton; in vec3 p; out vec4 o;
uint L3(vec2 g,vec3 n){ ivec3 i=ivec3(floor((p-org)/pas+.5+fa*g.x+fb*g.y)); if(any(lessThan(i,ivec3(0)))||any(greaterThanEqual(i,ivec3(dim)))) return 0u; return texelFetch(rem,ivec2(int(texelFetch(eti,i,0).r),0),0).r; }
uint L2(ivec2 i){ ivec2 s=textureSize(fe,0); if(any(lessThan(i,ivec2(0)))||any(greaterThanEqual(i,s))) return 0u; return texelFetch(rem,ivec2(int(texelFetch(fe,i,0).r),0),0).r; }
void main(){ float t; uint e[9]; vec2 q=vec2(dot(p,fa)-f0.x,f0.y-dot(p,fb)); vec2 f;
 if(fin>.5){ t=texture(fi,(q/.1+.5)/vec2(textureSize(fi,0))).r; q=q/.2+.5; ivec2 i=ivec2(floor(q)); f=fract(q)-.5; for(int k=0;k<9;k++) e[k]=L2(i+ivec2(k%3-1,k/3-1)); }
 else { if(vol<.5) discard; vec3 r=((p-org)/pas+.5)/dim; if(any(lessThan(r,vec3(0.)))||any(greaterThan(r,vec3(1.)))) discard; t=texture(irm,r).r; vec3 w=(p-org)/pas+.5; f=vec2(fract(dot(w,fa)),fract(dot(w,fb)))-.5; for(int k=0;k<9;k++) e[k]=L3(vec2(k%3-1,k/3-1),r); }
 // eticheta punctului: votul celor 9 vecini, cu ponderi netede, ca limitele să fie curbe, nu trepte
 vec2 a=.5*(.5-f)*(.5-f),b=.75-f*f,c2=.5*(.5+f)*(.5+f); float wx[3]=float[3](a.x,b.x,c2.x),wy[3]=float[3](a.y,b.y,c2.y); uint l=e[4]; float m1=1.,m2=0.; bool acelasi=true; for(int k=0;k<9;k++) if(e[k]!=l) acelasi=false;
 if(!acelasi){ m1=0.; for(int j=0;j<9;j++){ float s=0.; bool prima=true; for(int k=0;k<9;k++) if(e[k]==e[j]){ if(k<j) prima=false; s+=wx[k%3]*wy[k/3]; } if(!prima) continue; if(s>m1){ m2=m1; m1=s; l=e[j]; } else if(s>m2) m2=s; } }
 if(t<.06&&l==0u) discard; vec3 c=(gri>.5?vec3(pow(t,1.15)):vec3(.8,.72,.6))*ton; float mg=m1-m2,px=max(fwidth(dot(p,fa)),fwidth(dot(p,fb)))/(fin>.5?.2:pas);
 if(et>.5){ if(l>0u){ vec4 k=texelFetch(lut,ivec2(int(l),0),0); c=gri>.5?mix(c,k.rgb*(k.a>.71?.72+.6*t:k.a>.6?.58+.62*t:.3+.95*t),k.a):k.rgb*.95; } c*=1.-.5*(1.-smoothstep(.5,1.5,mg/max(px*1.4,.02)))*(acelasi?0.:1.); }
 if(sel>.5&&l==uint(sel+.5)) c=mix(c,vec3(.45,.9,.83),.75); o=vec4(pow(c,vec3(2.2)),1.);
 o=linearToOutputTexel(o); }`}));
  FU = felie.material.uniforms; felie.layers.enable(1); g.setAttribute('uv', new THREE.BufferAttribute(new Float32Array(8), 2));
  felie.matrixAutoUpdate = false; felie.matrix.copy(Tm); felie.matrixWorldNeedsUpdate = true; felie.frustumCulled = false; scena.add(felie);
}
/* Cu o singură emisferă la vedere, imaginea coronală sau axială se oprește și ea la linia mediană. */
const latFelie = a => a || st.emi === 'sd' ? CUTIE[a] : st.emi === 'd' ? [0, CUTIE[0][1]] : [CUTIE[0][0], 0];
/* Așază planul de tăiere și felia la poziția v. Se cheamă doar când există imagine pentru ea, ca modelul să nu rămână gol pe dinăuntru. */
function aseaza(ax, v) {
  const i = 'xyz'.indexOf(ax), [a, b] = AXE[ax], A = latFelie(a), B = CUTIE[b], P = felie.geometry.attributes.position, {pl, s} = planLa(ax, v), w = v + .06 * -s; plan.copy(pl); st.sec.taiat = ax; st.sec.vt = v; felie.emi = st.emi;
  [[A[0], B[0]], [A[1], B[0]], [A[1], B[1]], [A[0], B[1]]].forEach((q, k) => { const c = [0, 0, 0]; c[i] = w; c[a] = q[0]; c[b] = q[1]; P.setXYZ(k, ...c); }); P.needsUpdate = true; felie.geometry.computeBoundingSphere(); felie.geometry.computeBoundingBox();
  FU.fa.value.set(0, 0, 0).setComponent(a, 1); FU.fb.value.set(0, 0, 0).setComponent(b, 1);
}
function planLa(ax, v) {
  const i = 'xyz'.indexOf(ax), e = Ti.elements, n = new THREE.Vector3(e[i], e[4 + i], e[8 + i]), L = n.length(), s = st.sec.inv[ax] ? 1 : -1; n.divideScalar(L);
  return {pl: new THREE.Plane(n.multiplyScalar(s), s * (e[12 + i] - v) / L), s};
}
/* Culorile feliei sunt cele ale modelului, deci se rescriu când se schimbă paleta sau când un întreg se desface. */
function coloreazaFelie() {
  const lut = FU.lut.value.image.data, c = new THREE.Color(); let alt = false;
  [...LISTA, ...INTREGI].forEach((s, i) => { if (i >= NLUT - 1) return; c.set(culoare(s)).convertLinearToSRGB(); [c.r * 255, c.g * 255, c.b * 255, st.nat && difera() && distinct(s) && !/^(ventriculus|aqueductus)/.test(s.id) ? inMasa(s) || /^corpus-callosum/.test(s.id) ? 184 : 176 : 128].forEach((v, k) => { v = Math.floor(v); if (lut[(i + 1) * 4 + k] !== v) { lut[(i + 1) * 4 + k] = v; alt = true; } }); });
  if (alt) { FU.lut.value.needsUpdate = true; lut.gata = (lut.gata || 0) + 1; }
}
function vopsesteFelie() {
  if (!felie) return; const d = st.sec; felie.visible = !!(d.ax && d.ax !== 'c' && d.taiat === d.ax && (IRM || finA)); if (!felie.visible) return;
  coloreazaFelie(); FU.et.value = d.et ? 1 : 0; FU.gri.value = d.irm ? 1 : 0; st.cul ? FU.ton.value.set(.80, .56, .52) : st.nat ? FU.ton.value.set(.94, .82, .75) : FU.ton.value.set(1, .97, .95); FU.sel.value = st.sel ? st.sel.nr : 0;
  let alt = !remT.gata; LISTA.forEach((s, i) => { const n = inFelie(s).nr; if (REM[i + 1] !== n) { REM[i + 1] = n; alt = true; } }); if (alt) { remT.gata = (remT.gata || 0) + 1; remT.needsUpdate = true; }
  if (!simplu) probeaza(); if (simplu) picteaza();
}
/* Proba plăcii video. Unele telefoane refuză texturile secțiunii fără să anunțe, iar felia nu se mai vede. O desenăm o dată mic, separat imaginea și etichetele,
   și numărăm pixelii. Dacă lipsesc, felia este compusă de procesor și trimisă ca o imagine obișnuită. */
let simplu = /[?&]simplu/.test(location.search) ? 'cerut în adresă' : ''; const PROBAT = new Set();
R.debug.onShaderError = (gl, pr, vs, fs) => { const t = [gl.getProgramInfoLog(pr), gl.getShaderInfoLog(vs), gl.getShaderInfoLog(fs)].join(' ').trim(); console.error('shader', t); if ((gl.getShaderSource(fs) || '').includes('usampler3D eti')) simplu ||= 'shader: ' + t.slice(0, 160); };
function probeaza() {
  const mod = FU.fin.value ? 'fin' : 'vol'; if (PROBAT.has(mod)) return; const F = finA || felieVolum(st.sec.taiat, st.sec.vt); let n = 0; for (let k = 0; k < F.d.length; k += 7) if (F.d[k]) n++; if (n * 7 < F.d.length * .12) return; PROBAT.add(mod);
  const c = new THREE.OrthographicCamera(-80, 80, 80, -80, 1, 500), m = new THREE.Vector3(0, -15, 6).setComponent('xyz'.indexOf(st.sec.taiat), st.sec.vt).applyMatrix4(Tm), N = 40, rt = new THREE.WebGLRenderTarget(N, N), px = new Uint8Array(N * N * 4), fond = scena.background, cl = R.getClearColor(new THREE.Color()), ca = R.getClearAlpha(), pas = [];
  c.layers.set(1); c.up.set(0, st.sec.taiat === 'z' ? 0 : 1, st.sec.taiat === 'z' ? 1 : 0); c.position.copy(m).addScaledVector(plan.normal, -250); c.lookAt(m); const v = [FU.et.value, FU.gri.value, FU.sel.value, FU.ton.value.clone()];
  try {
    scena.background = null; R.setClearColor(0, 0); R.setRenderTarget(rt); FU.sel.value = 0;
    for (const [et, gri, ton] of [[0, 1, 1], [1, 0, 0]]) { FU.et.value = et; FU.gri.value = gri; FU.ton.value.setScalar(ton); R.clear(); R.render(scena, c); R.readRenderTargetPixels(rt, 0, 0, N, N, px); let k = 0; for (let i = 0; i < px.length; i += 4) if (px[i] + px[i + 1] + px[i + 2] > 24) k++; pas.push(k); }
  } catch (e) { console.error(e); pas.push(0); }
  R.setRenderTarget(null); R.setClearColor(cl, ca); scena.background = fond; rt.dispose(); [FU.et.value, FU.gri.value, FU.sel.value] = v; FU.ton.value.copy(v[3]);
  if (Math.min(...pas) < N * N * .03) simplu ||= `proba ${mod}: ${pas.join('/')}`;
}
/* Varianta compusă de procesor: aceleași culori și limite ca în shader. */
function felieVolum(ax, v) {
  if (IRM.f?.ch === ax + v) return IRM.f; const i = 'xyz'.indexOf(ax), [a, b] = AXE[ax], pasi = [1, IRM.dim[0], IRM.dim[0] * IRM.dim[1]], w = IRM.dim[a], h = IRM.dim[b], c = Math.round((v - IRM.org[i]) / IRM.pas), g = new Uint8Array(w * h), d = new Uint16Array(w * h);
  if (c >= 0 && c < IRM.dim[i]) for (let y = 0, k = 0; y < h; y++) for (let x = 0, o = c * pasi[i] + y * pasi[b]; x < w; x++, k++, o += pasi[a]) { g[k] = IRM.d[o]; d[k] = etichete[o]; }
  return IRM.f = {ch: ax + v, ax, g, d, w, h, W: w, H: h, uv: (p, q) => [((p - IRM.org[a]) / IRM.pas + .5) / w, ((q - IRM.org[b]) / IRM.pas + .5) / h]};
}
function griFin(f) { // tonurile de gri ale secțiunii fine, citite din imagine
  if (f.g) return; const im = f.t.image, c = document.createElement('canvas'); f.W = c.width = im.width; f.H = c.height = im.height; const x = c.getContext('2d', {willReadFrequently: true}); x.drawImage(im, 0, 0); const p = x.getImageData(0, 0, f.W, f.H).data; f.g = new Uint8Array(f.W * f.H); for (let i = 0; i < f.g.length; i++) f.g[i] = p[4 * i]; c.width = c.height = 0;
  const [a, b] = AXE[f.ax]; f.uv = (p, q) => [((p - CUTIE[a][0]) / .1 + .5) / f.W, ((CUTIE[b][1] - q) / .1 + .5) / f.H];
}
function compune(F) {
  const {g, w, h, W, H} = F, d = F.d.map(n => REM[n]), r = Math.round(W / w), O = new Uint8Array(W * H * 4), [T0, T1, T2] = FU.ton.value.toArray(), et = FU.et.value, gri = FU.gri.value, sel = FU.sel.value, lut = FU.lut.value.image.data, G = Float32Array.from({length: 256}, (_, i) => (i / 255) ** 1.15 * 255), e = new Uint16Array(9);
  const col = new Uint8Array(w * h); // 1 unde toți cei 9 vecini au aceeași etichetă
  for (let y = 1; y < h - 1; y++) for (let x = 1; x < w - 1; x++) { const k = x + w * y, l = d[k]; if (d[k - 1] === l && d[k + 1] === l && d[k - w] === l && d[k + w] === l && d[k - w - 1] === l && d[k - w + 1] === l && d[k + w - 1] === l && d[k + w + 1] === l) col[k] = 1; }
  const pond = f => [.5 * (.5 - f) ** 2, .75 - f * f, .5 * (.5 + f) ** 2], P = Array.from({length: r}, (_, i) => { const q = i / r + .5; return [Math.floor(q), pond(q - Math.floor(q) - .5)]; });
  for (let y = 0, o = 0, k = 0; y < H; y++) {
    const [dy, wy] = P[y % r], ly = Math.min(h - 1, (y / r | 0) + dy);
    for (let x = 0; x < W; x++, o += 4, k++) {
      const [dx, wx] = P[x % r], lx = Math.min(w - 1, (x / r | 0) + dx), q = lx + w * ly; let l = d[q], um = 1; const t = g[k];
      if (!col[q]) {
        let m1 = 0, m2 = 0, la = l; for (let j = 0; j < 9; j++) { const X = lx + j % 3 - 1, Y = ly + (j / 3 | 0) - 1; e[j] = X < 0 || Y < 0 || X >= w || Y >= h ? 0 : d[X + w * Y]; }
        for (let j = 0; j < 9; j++) { let z = 0, prima = true; for (let i = 0; i < 9; i++) if (e[i] === e[j]) { if (i < j) { prima = false; break; } z += wx[i % 3] * wy[i / 3 | 0]; } if (!prima) continue; if (z > m1) { m2 = m1; m1 = z; la = e[j]; } else if (z > m2) m2 = z; }
        l = la; const u = Math.max(0, Math.min(1, (m1 - m2) * r / 1.4 - .5)); um = 1 - .5 * (1 - u * u * (3 - 2 * u));
      }
      if (t < 15 && !l) continue; let A = (gri ? G[t] : 204) * T0, B = (gri ? G[t] : 184) * T1, C = (gri ? G[t] : 153) * T2;
      if (et) { if (l) { const z = 4 * l; if (gri) { const p = lut[z + 3] / 255, q = 1 - p, q2 = p * (p > .71 ? .72 + .6 * t / 255 : p > .6 ? .58 + .62 * t / 255 : .3 + .95 * t / 255); A = A * q + lut[z] * q2; B = B * q + lut[z + 1] * q2; C = C * q + lut[z + 2] * q2; } else { A = lut[z] * .95; B = lut[z + 1] * .95; C = lut[z + 2] * .95; } } A *= um; B *= um; C *= um; }
      if (sel && l === sel) { A = A * .25 + 86; B = B * .25 + 172; C = C * .25 + 159; }
      O[o] = Math.min(255, A); O[o + 1] = Math.min(255, B); O[o + 2] = Math.min(255, C); O[o + 3] = 255;
    }
  }
  return O;
}
function picteaza() {
  if (!felie.simpla) { felie.simpla = felie.material = new THREE.MeshBasicMaterial({side: THREE.DoubleSide, alphaTest: .5}); console.warn('Secțiunea este compusă de procesor:', simplu); if (IRM) { FU.irm.value.dispose(); FU.eti.value.dispose(); } }
  const F = finA || felieVolum(st.sec.taiat, st.sec.vt); if (finA) griFin(F); const M = felie.simpla, ch = [st.emi, st.sec.taiat, st.sec.vt, F.W, FU.et.value, FU.gri.value, FU.sel.value, FU.ton.value.x, remT.gata, FU.lut.value.image.data.gata].join(); if (M.ch === ch) return; M.ch = ch;
  const t = new THREE.DataTexture(compune(F), F.W, F.H); t.colorSpace = THREE.SRGBColorSpace; t.magFilter = THREE.LinearFilter; t.minFilter = THREE.LinearMipmapLinearFilter; t.generateMipmaps = true; t.anisotropy = 4; t.needsUpdate = true; if (M.map) M.map.dispose(); else M.needsUpdate = true; M.map = t;
  const [a, b] = AXE[F.ax], A = latFelie(a), B = CUTIE[b], U = felie.geometry.attributes.uv; [[A[0], B[0]], [A[1], B[0]], [A[1], B[1]], [A[0], B[1]]].forEach((q, k) => U.setXY(k, ...F.uv(...q))); U.needsUpdate = true;
}
const FINE = new Map(); let finT = 0, finA = null; // secțiunile fine deja încărcate (ultimele 8) și cea afișată
function aduceFina(ax, v) {
  const ch = ax + v; let f = FINE.get(ch); if (f) { FINE.delete(ch); FINE.set(ch, f); return f.p; }
  f = {ax, v}; f.p = Promise.all([octeti(`data/sectiuni/${ch}.webp`).then(b => createImageBitmap(new Blob([b], {type: 'image/webp'}), {colorSpaceConversion: 'none', premultiplyAlpha: 'none'})), octeti(`data/sectiuni/${ch}.bin${VER}`)]).then(([im, b]) => {
    const u = (i) => b[i] | b[i + 1] << 8, w = u(0), h = u(2), n = u(4), d = new Uint16Array(w * h), r = new Uint8Array(w); let o = 6 + 2 * n, k = 0; const pal = Array.from({length: n}, (_, i) => u(6 + 2 * i)); for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { r[x] ^= b[o++]; d[k++] = pal[r[x]]; } // fiecare rând este scris ca diferență (XOR) față de cel de deasupra
    const t = new THREE.Texture(im); t.format = THREE.RedFormat; t.flipY = false; t.unpackAlignment = 1; t.minFilter = THREE.LinearMipmapLinearFilter; t.anisotropy = 4; t.needsUpdate = true; Object.assign(f, {t, e: tex2(d, w, h), d, w, h});
    while (FINE.size > 8) { const [c0, x] = FINE.entries().next().value; if (x === finA) break; FINE.delete(c0); if (FU.fi.value === x.t) { FU.fi.value = null; FU.fe.value = GOL; } x.t?.dispose(); x.t?.image.close(); x.e?.dispose(); } return f;
  }).catch(e => { FINE.delete(ch); throw e; }); FINE.set(ch, f); return f.p;
}
const GOL = tex2(new Uint16Array(1), 1, 1), inCutie = (ax, v) => { const [a, b] = CUTIE['xyz'.indexOf(ax)]; return v > a && v < b; };
function cereFina(ax, v) {
  clearTimeout(finT); const gata = FINE.get(ax + v)?.d; const pune = f => { if (st.sec.ax !== ax || st.sec.v[ax] !== v) return; const [a, b] = AXE[ax]; finA = f; FU.fi.value = f.t; FU.fe.value = f.e; FU.f0.value.set(CUTIE[a][0], CUTIE[b][1]); FU.fin.value = 1; aseaza(ax, v); aplica(); };
  if (gata) { aduceFina(ax, v).then(pune); incarcaIRM(); return; }
  if (IRM) { finA = null; FU.fin.value = 0; } if (!inCutie(ax, v)) { incarcaIRM(); return; }
  finT = setTimeout(() => { const ch = 'fin' + ax + v; inLucru.set(ch, 'secțiunea'); progres(); aduceFina(ax, v).then(f => { pune(f); if (!navigator.connection?.saveData && finA === f) for (const d of [1, -1]) if (inCutie(ax, v + d)) aduceFina(ax, v + d).catch(() => {}); }, e => { console.error(e); if (!IRM) anunta('Nu am putut încărca secțiunea. Verifică internetul și mișcă puțin cursorul ca să reîncerc.'); }).finally(() => { inLucru.delete(ch); progres(); incarcaIRM(); }); }, FINE.size ? 110 : 0);
}
function incarcaIRM() {
  if (felieP) return felieP;
  // Pe dispozitive cu memorie puțină se citește fiecare al doilea voxel (1 mm în loc de 0,5 mm).
  const pas2 = (navigator.deviceMemory || 8) <= 4 ? 2 : 1; inLucru.set('irm', NUMEF.irm); progres();
  felieP = octeti('data/irm.json').then(b => JSON.parse(new TextDecoder().decode(b))).then(async j => {
    total += j.marime; progres(); const [X, Y, Z] = j.dim, [nx, ny, nz] = j.dim.map(k => Math.ceil(k / pas2)), n = nx * ny * nz, d = new Uint8Array(n), luat = f => { let u = 0; return octeti(f, k => { primit += k - u; u = k; progres(); }); };
    const per = j.col * j.rand, pz = document.createElement('canvas'); pz.width = j.col * X; pz.height = j.rand * Y; const cx = pz.getContext('2d', {willReadFrequently: true});
    const fis = Array.from({length: j.fis}, (_, f) => luat(`data/irm-${f}.webp`)), pe = luat('data/etichete.bin' + VER); pe.catch(() => {}); fis.forEach(q => q.catch(() => {}));
    for (let f = 0; f < j.fis; f++) {
      const im = await createImageBitmap(new Blob([await fis[f]], {type: 'image/webp'}), {colorSpaceConversion: 'none'}); fis[f] = null; cx.drawImage(im, 0, 0); im.close();
      for (let q = 0; q < per && f * per + q < Z; q++) {
        const z = f * per + q; if (z % pas2) continue; const px = cx.getImageData(q % j.col * X, Math.floor(q / j.col) * Y, X, Y).data; let o = z / pas2 * nx * ny;
        for (let y = 0; y < Y; y += pas2) for (let x = 0, a = y * X * 4; x < X; x += pas2, a += 4 * pas2) d[o++] = px[a];
      }
    }
    pz.width = pz.height = 0; const e = await pe, N = X * Y * Z; etichete = new Uint16Array(n); let o = 0;
    for (let z = 0; z < Z; z += pas2) for (let y = 0; y < Y; y += pas2) for (let x = 0, a = X * (y + Y * z); x < X; x += pas2, a += pas2) etichete[o++] = e[a] | e[N + a] << 8;
    IRM = {org: j.org, dim: [nx, ny, nz], pas: j.pas * pas2, d};
    if (!simplu) { FU.irm.value.dispose(); FU.eti.value.dispose(); FU.irm.value = tex3(d, IRM.dim); FU.eti.value = tex3(etichete, IRM.dim, 1); } FU.org.value.set(...IRM.org); FU.dim.value.set(...IRM.dim); FU.pas.value = IRM.pas; FU.vol.value = 1;
  }).catch(e => { console.error(e); felieP = null; if (!finA) anunta('Nu am putut încărca imaginea IRM. Verifică internetul și mișcă puțin cursorul ca să reîncerc.'); }).finally(() => { inLucru.delete('irm'); progres(); const d = st.sec; if (IRM && d.ax && d.ax !== 'c' && (d.taiat !== d.ax || d.vt !== d.v[d.ax])) sectiune(); else aplica(); });
  return felieP;
}
const SEG = [];
function axaLa(y) { // punctul de pe axul măduvei la înălțimea y și direcția axului
  const a = META.ax; let i = 0; while (i < a.length - 2 && a[i + 1][0] < y) i++; const t = (y - a[i][0]) / (a[i + 1][0] - a[i][0]), z = a[i][1] + t * (a[i + 1][1] - a[i][1]);
  const j = Math.max(0, i - 1), k = Math.min(a.length - 1, i + 2); return {p: new THREE.Vector3(0, y, z), t: new THREE.Vector3(0, a[k][0] - a[j][0], a[k][1] - a[j][1]).normalize()};
}
function axaMaduva(f) { const y0 = SEG[0].sus - 1, y1 = SEG[SEG.length - 1].jos + 1; return axaLa(y0 + (y1 - y0) * f); } // f in 0..1, de sus in jos
function sectiune() {
  const d = st.sec; $('axe').querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.a === d.ax)); $('sec-corp').hidden = !d.ax;
  if (!d.ax) { aplica(); return; }
  $('sec-irm').hidden = d.ax === 'c'; const v = d.v[d.ax], sens = d.inv[d.ax] ? -1 : 1;
  if (d.ax === 'c') {
    const {p, t} = axaMaduva(v); d.taiat = ''; plan.setFromNormalAndCoplanarPoint(t.clone().multiplyScalar(-sens), p); d.p = p; d.n = plan.normal.clone().negate();
    const s = SEG.find(s => p.y <= s.sus && p.y >= s.jos) || SEG.reduce((a, b) => Math.abs(b.mij - p.y) < Math.abs(a.mij - p.y) ? b : a); $('poz-t').textContent = 'segment ' + s.nume; $('poz').value = Math.round(v * 1000);
    $('sec-nota').textContent = 'Albastru: căi senzoriale, ascendente. Roșu: căi motorii, descendente. Literele arată de unde vin sau unde ajung fibrele: S sacral, L lombar, T toracal, C cervical. Atinge un tract ca să afli despre el.'; incarcaMaduva();
    if (MAD.niv) { let i = 0; MAD.niv.forEach((r, k) => { if (Math.abs(r.y - p.y) < Math.abs(MAD.niv[i].y - p.y)) i = k; }); MAD.i = i; const E = new THREE.Vector3(0, -t.z, t.y), X = new THREE.Vector3(1, 0, 0); MAD.fata.matrix.makeBasis(X, E, new THREE.Vector3().crossVectors(X, E)).setPosition(p.clone().addScaledVector(d.n, .01)); MAD.fata.matrixWorldNeedsUpdate = true; }
  } else {
    const i = 'xyz'.indexOf(d.ax); d.n = planLa(d.ax, v).pl.normal.negate();
    $('poz').value = Math.round((v - LIM[d.ax][0]) / (LIM[d.ax][1] - LIM[d.ax][0]) * 1000);
    $('poz-t').textContent = d.ax === 'x' ? (v === 0 ? 'linia mediană' : Math.abs(v) + ' mm ' + (v < 0 ? 'la stânga' : 'la dreapta')) : d.ax.toUpperCase() + ' = ' + v + ' mm (MNI)';
    $('sec-nota').textContent = 'Atinge o zonă colorată ca să afli ce structură este. În această imagine substanța cenușie este mai deschisă decât cea albă.';
    if (!felie) faFelie(); if (IRM) aseaza(d.ax, v); cereFina(d.ax, v);
    const c = [0, -18, 4]; c[i] = v; d.p = new THREE.Vector3(...c).applyMatrix4(Tm);
  }
  aplica();
}
function privesteSectiunea() { const d = st.sec; if (!d.ax) return; const z = panouLiber(), k = 2 * Math.tan(cam.fov * Math.PI / 360) / innerHeight, [lat, inalt] = {x: [205, 215], y: [165, 200], z: [165, 205], c: mobil.matches ? [23.5, 24] : z.w < 480 ? [42, 22] : [30, 17]}[d.ax]; const dist = Math.max(lat / (z.w * k), inalt / (z.h * k)); const sus = d.ax === 'c' || d.ax === 'z' ? new THREE.Vector3(0, 0, 1) : new THREE.Vector3(0, 1, 0); const dir = d.n.clone(); dir.addScaledVector(sus, d.ax === 'c' ? .5 : -.03).normalize(); mergi(d.p.clone(), dir, dist); }

/* ---------- camera ---------- */
let zbor = null;
function panouLiber() { // zona liberă a ecranului, pentru centrare
  if (mobil.matches) { const h = $('panou').classList.contains('des') ? $('panou').offsetHeight : (!$('fisa').hidden ? $('fisa').offsetHeight : 40), b = $('file').offsetHeight + 12; return {x: 0, y: (h + b - 50) / 2, w: innerWidth, h: Math.max(160, innerHeight - h - b - 50)}; }
const l = 344, r = innerWidth > 1180 || !$('fisa').hidden || st.sec.ax ? 344 : 0; return {x: (l - r) / 2, y: 12, w: Math.max(200, innerWidth - l - r), h: innerHeight - 56 - 96};
}
let decX = 0, decY = 0;
function dimensiune() { R.setSize(innerWidth, innerHeight, false); cam.aspect = innerWidth / innerHeight; const z = panouLiber(); decX = z.x; decY = z.y; cam.setViewOffset(innerWidth, innerHeight, -decX, decY, innerWidth, innerHeight); cam.updateProjectionMatrix(); redeseneaza(); }
function mergi(c, dir, dist) {
  dimensiune(); const p1 = c.clone().addScaledVector(dir, dist);
  if (calm.matches || document.hidden) { cam.position.copy(p1); ctl.target.copy(c); ctl.update(); redeseneaza(); return; }
  zbor = {t: performance.now(), p0: cam.position.clone().sub(ctl.target), c0: ctl.target.clone(), p1: p1.sub(c), c1: c.clone()}; redeseneaza();
}
function incadreaza(list, dir, f = 1) {
  const b = new THREE.Box3(); list.forEach(s => { const [x, y, z, a, c, d] = s.b; b.expandByPoint(new THREE.Vector3(x, y, z)); b.expandByPoint(new THREE.Vector3(x + a, y + c, z + d)); }); if (b.isEmpty()) return;
  dimensiune(); const c = b.getCenter(new THREE.Vector3()); dir = (dir || cam.position.clone().sub(ctl.target)).clone().normalize(); const z = panouLiber();
  const drt = new THREE.Vector3(0, 1, 0).cross(dir).normalize(), sus = dir.clone().cross(drt), sz = b.getSize(new THREE.Vector3()); const pr = v => Math.abs(v.x) * sz.x + Math.abs(v.y) * sz.y + Math.abs(v.z) * sz.z;
  const k = 2 * Math.tan(cam.fov * Math.PI / 360) / innerHeight; mergi(c, dir, Math.max(pr(drt) / (z.w * k), pr(sus) / (z.h * k), 18) * 1.04 * f + pr(dir) * .5);
}
/* Dacă telefonul nu ține pasul, imaginea se desenează mai grosier cât se mișcă și la rezoluție plină când stă. */
let tDes = 0, lent = 0;
function masoara(t) {
  const dt = t - tDes; tDes = t; if (dt > 500) { lent = 0; return; }
  lent = Math.max(0, lent + (dt > 30 ? 1 : -.5)); if (lent > 10 && clarM > 1) { clarM = Math.max(1, clarM * .7); lent = 0; }
  if (clar > clarM) claritate(clarM);
}
function cadru(t) {
  requestAnimationFrame(cadru);
  if (zbor) { const k = Math.min(1, (t - zbor.t) / 650), e = k < .5 ? 4 * k ** 3 : 1 - (-2 * k + 2) ** 3 / 2; const r = THREE.MathUtils.lerp(zbor.p0.length(), zbor.p1.length(), e), d = zbor.p0.clone().normalize().lerp(zbor.p1.clone().normalize(), e); if (d.lengthSq() < 1e-4) d.set(0, 0, 1); ctl.target.lerpVectors(zbor.c0, zbor.c1, e); cam.position.copy(ctl.target).addScaledVector(d.normalize(), r); if (k >= 1) zbor = null; murdar = true; }
  ctl.update();
  if (!murdar && clar < CLAR && t - tDes > 180) { claritate(CLAR); murdar = true; tDes = -1e4; }
  if (murdar) { tMut = t; libVechi = true; } else if (libVechi && t - tMut > 260 && !zbor && !inLucru.size) { libVechi = false; if (liber()) { numeLiber(); CAM_LIB.copy(cam.quaternion); scrieEtichete(true); orientare(); puneEtichete(); } numeInMers(); }
  if (murdar) { murdar = false; masoara(t); const d = cam.position.distanceTo(ctl.target); cam.near = Math.max(.5, d / 60); cam.far = d + 4000; cam.updateProjectionMatrix(); R.render(scena, cam); if (inMaduva() && MAD.fata.visible && MAD.sg !== semne().join()) { MAD.sg = semne().join(); aplica(); } orientare(); puneEtichete(); numeInMers(); verificaAcoperite(); scara(d); }
}

/* ---------- orientarea: ce parte a corpului se află la marginile ecranului ---------- */
const DIR = [['Stânga', 'Dreapta'], ['Superior', 'Inferior'], ['Anterior', 'Posterior']];
function orientare() {
  const e = cam.matrixWorld.elements, z = panouLiber(), cx = innerWidth / 2 + z.x, cy = innerHeight / 2 - z.y;
  for (const [id, k, sg, x, y] of [['o-st', 0, -1, cx - z.w / 2 + 10, ETI.length || mobil.matches ? cy - z.h / 2 + 10 : cy], ['o-dr', 0, 1, cx + z.w / 2 - 10, ETI.length || mobil.matches ? cy - z.h / 2 + 10 : cy], ['o-su', 4, 1, cx, cy - z.h / 2 + 4], ['o-jo', 4, -1, cx, cy + z.h / 2 - 8]]) {
    const v = [0, 1, 2].map(i => e[k + i] * sg), i = v.reduce((m, q, j) => Math.abs(q) > Math.abs(v[m]) ? j : m, 0), o = $(id); const t = Math.abs(v[i]) > .8 ? DIR[i][v[i] > 0 ? 0 : 1] : '';
    if (o.textContent !== t) o.textContent = t; const p = `translate(${Math.round(x)}px,${Math.round(y)}px)`; if (o.style.transform !== p) o.style.transform = p;
  }
}

/* ---------- alegerea structurilor ---------- */
const raza = new THREE.Raycaster(); raza.params.Line.threshold = .9; let costHover = 0;
function sub(x, y) {
  raza.setFromCamera(new THREE.Vector2(x / innerWidth * 2 - 1, -(y / innerHeight) * 2 + 1), cam); raza.params.Line.threshold = Math.min(1.5, cam.position.distanceTo(ctl.target) / 350);
  const ok = LISTA.filter(s => s.m && s.m.visible && (!st.iso || st.iso.has(s.id)) && (s._o ?? 1) > .3).map(s => s.m); const h = raza.intersectObjects(ok.concat(taieturi()), false).filter(i => !i.object.material.clippingPlanes || plan.distanceToPoint(i.point) >= -.01);
  if (inMaduva() && MAD.fata.visible) { const m = subMaduva(raza.ray); if (m !== undefined) { const q = raza.ray.intersectPlane(plan, new THREE.Vector3()); if (!h[0] || q && h[0].distance > q.distanceTo(raza.ray.origin) - .02) return m; } }
  let f = null; if (felie && felie.visible && !(h[0] && inFereastra())) { const q = raza.intersectObject(felie, false)[0]; if (q) {
    const m = q.point.clone().applyMatrix4(Ti).toArray(); let n = -1, plin = false;
    if (finA) { const [a, b] = AXE[finA.ax], x = Math.round((m[a] - CUTIE[a][0]) / .2), y = Math.round((CUTIE[b][1] - m[b]) / .2); if (x >= 0 && y >= 0 && x < finA.w && y < finA.h) n = finA.d[x + finA.w * y]; }
    if (n <= 0 && IRM) { const [nx, ny, nz] = IRM.dim, i = m.map((v, k) => Math.round((v - IRM.org[k]) / IRM.pas)); if (i.every((v, k) => v >= 0 && v < IRM.dim[k])) { const o = i[0] + nx * (i[1] + ny * i[2]); if (n < 0) n = etichete[o]; plin = IRM.d[o] > 25; } }
    if (n > 0 && (!h[0] || q.distance <= h[0].distance + .3)) f = LISTA[REM[n] - 1] || INTREGI[REM[n] - 1 - LISTA.length]; else if (n <= 0 && plin && h[0] && q.distance < h[0].distance) return null;
  } }
  if (f || !h[0]) return f; const s = dinLovitura(h[0]); return s.ans && !s.ans.supr ? inIntreg(s) : girus(s);
}
let jos = null; const degete = new Set();
cv.addEventListener('pointerdown', e => { degete.add(e.pointerId); jos = degete.size === 1 ? {x: e.clientX, y: e.clientY, t: performance.now()} : null; $('eticheta').hidden = true; zbor = null; });
const ridicat = e => degete.delete(e.pointerId); cv.addEventListener('pointercancel', ridicat);
cv.addEventListener('pointerup', e => { ridicat(e); if (!jos || Math.hypot(e.clientX - jos.x, e.clientY - jos.y) > 6 || performance.now() - jos.t > 600) return; tAtins = performance.now(); const s = sub(e.clientX, e.clientY); selecteaza(s, false); });
/* Pe telefon, fișa apare sub deget înainte ca browserul să trimită `click`, iar atingerea ar apăsa din greșeală un buton din ea. */
let tAtins = -1e9; document.addEventListener('click', e => { if (performance.now() - tAtins < 400 && e.target.closest('#fisa')) { e.preventDefault(); e.stopPropagation(); } }, true);
let th = 0; cv.addEventListener('pointermove', e => { clearTimeout(th); if (e.pointerType !== 'mouse' || e.buttons || costHover > 60) { $('eticheta').hidden = true; return; } const {clientX: x, clientY: y} = e; th = setTimeout(() => { const t0 = performance.now(), s = sub(x, y), t = $('eticheta'); costHover = costHover * .7 + (performance.now() - t0) * .3; t.hidden = !s; if (s) { t.textContent = numeComplet(s); t.style.left = Math.min(x + 14, innerWidth - 290) + 'px'; t.style.top = Math.max(4, y - 34) + 'px'; } }, 70); });
cv.addEventListener('pointerleave', () => { clearTimeout(th); $('eticheta').hidden = true; });
const numeComplet = s => s.ro + (LAT[s.s] ? ' · ' + LAT[s.s] : '');

/* Un relief al trunchiului se vede doar de pe partea lui: dacă privirea e din partea opusă, se rotește într-acolo. */
const RELIEF_FATA = /^(pyramis|decussatio-pyr|sulcus-basilaris|basis-pedunculi|fossa-interped)/, RELIEF_SPATE = /^(lamina-tecti|eminentia-med|area-(vest|post)|colliculus-fac|striae-med|trigonum-nervi|tuberculum-(grac|cune))/;
function dinFata(s) {
  const z = s.g !== 'bs' ? 0 : RELIEF_FATA.test(s.id) ? 1 : RELIEF_SPATE.test(s.id) ? -1 : 0, d = cam.position.clone().sub(ctl.target).normalize();
  return z && d.z * z < .5 ? V3(.3, z > 0 ? .05 : .3, .94 * z) : null;
}
async function selecteaza(s, zboara = true) {
  st.sel = s || null; st.nod = null;
  if (s) {
    if (dosar(s)) aduceTaietura(dosar(s)); // următorul pas este adesea „Ascunde” sau „Izolează”
    if (!inVedere(s)) { arata([s]); if (!emisfera(s)) st.emi = 'sd'; bara(); arbore(); } else if (opac(s) < .3) parti(s).forEach(x => st.ops.set(x.id, 1));
    try { history.replaceState(null, '', '#' + s.id); } catch (e) {}
  } else try { history.replaceState(null, '', location.pathname + location.search); } catch (e) {}
  fisa(); aplica(); if (s && zboara && inMaduva() && MAD.fata.visible && (s.g === 'mw' || s.g === 'mg')) { dimensiune(); privesteSectiunea(); } else if (s && zboara) { await aduce(s.f); if (st.sel === s) incadreaza([s], dinFata(s), (m => m > 200 ? 1.1 : m > 70 ? 1.5 : 2.6)(s.b[3] + s.b[4] + s.b[5])); } else dimensiune();
}
function izoleaza(ids, nume) { if (ids) for (const i of [...ids]) S.get(i)?.virt && S.get(i).parti.forEach(s => ids.add(s.id)); st.iso = ids; $('iso-bara').hidden = !ids; if (ids) $('iso-bara').firstElementChild.textContent = 'Izolat: ' + nume; aplica(); }
const bt = (t, fn, cls = '') => el('button', {type: 'button', textContent: t, onclick: fn, className: cls});
const nrS = n => n === 1 ? 'o structură' : n + (n % 100 < 20 && n % 100 > 0 ? '' : ' de') + ' structuri';
function drum(id) { const l = lant(id); return el('nav', {className: 'drum', ariaLabel: 'Face parte din'}, ...l.map(n => bt(n.nume, () => fisaNod(n)))); }
const inchide = () => el('button', {type: 'button', className: 'x', textContent: '×', ariaLabel: 'Închide fișa', onclick: () => selecteaza(null)});
function fisa() {
  const s = st.sel, f = $('fisa'); if (!s && st.nod) return; f.hidden = !s; if (!s) { f.replaceChildren(); return; } if (mobil.matches) panou(null);
  const pr = PRECIZIE[s.fid], per = s.virt ? s.per : LISTA.find(x => x !== s && x.la === s.la && x.g === s.g && x.s !== 'v' && s.s && s.s !== 'v'), l = lant(s.in), un = s.virt ? null : s.gir || s.ans && !s.ans.supr && s.ans, par = l[l.length - 1], org = l.findLast(n => n.o) || par;
  const but = el('div', {className: 'butoane'}, bt('Ascunde', () => ascunde(lobul(s))), bt(st.iso?.has(s.id) ? 'Arată și restul' : 'Izolează', () => { st.iso?.has(s.id) ? izoleaza(null) : izoleaza(new Set(lobul(s).map(x => x.id)), s.g === 'cbl' ? s.ro : numeComplet(s)); fisa(); }), bt('Centrează', () => incadreaza([s], null, 1.8)));
  if (s.parti) but.append(...butoaneParti(s.k || s.g)); else if (s.g === 'bs' && s.ans) but.append(butonRelief(s.ans.k)); else if (un || s.tot) but.append(butonNuclei(un ? un.k : s.g)); if (per) but.append(bt('Partea ' + (per.s === 's' ? 'stângă' : 'dreaptă'), () => selecteaza(per)));
  const tot = el('div', {className: 'butoane'}, ...[...new Set([par, org])].map(n => bt('Ascunde tot: ' + n.nume, () => ascunde(n.toate), 'lat')));
  const dl = el('dl'); const r = (a, b) => dl.append(el('dt', {textContent: a}), el('dd', {textContent: b}));
  if (s.vol) r(s.va ? 'Volum în atlas' : 'Volum în sursă', s.vol.toLocaleString('ro') + ' mm³'); if (s.cnt) r('Linii de flux', String(s.cnt)); if (ENCEFAL.has(s.g)) r('Centru MNI', s.p.join(', ') + ' mm'); if (s.cp) r('Curs, pagina', s.cp.join(', ')); r('Sursă', SURSA[s.src]); r('Identificator', s.id);
  const p = el('p', {className: 'prec'}, el('b'), el('span', {textContent: pr[1]})); p.style.setProperty('--cul', pr[0]);
  f.replaceChildren(inchide(), drum(s.in), el('h2', {textContent: s.ro}), el('p', {className: 'la', textContent: s.la + (LAT[s.s] ? ', ' + LAT[s.s] : '')}), ...(s.n ? [el('p', {textContent: s.n})] : []), ...notaLobul(s), but, tot, p, dl); f.scrollTop = 0;
}
/* fișa unui întreg: cerebelul, un lob, hipotalamusul… */
function fisaNod(n) {
  st.sel = null; st.nod = n; const f = $('fisa'); f.hidden = false; if (mobil.matches) panou(null); if (!n.toate.some(inVedere)) { arata(n.toate); bara(); arbore(); }
  const li = [...n.copii.map(c => bt(c.nume, () => fisaNod(c))), ...n.ale.filter(s => !s.asc).map(s => bt(numeComplet(s), () => selecteaza(s, false)))];
  f.replaceChildren(inchide(), ...(n.p ? [drum(n.p)] : []), el('h2', {textContent: n.nume}), el('p', {className: 'la', textContent: 'Întreg format din ' + nrS(n.toate.length)}),
    el('div', {className: 'butoane'}, bt('Ascunde tot', () => { ascunde(n.toate); st.nod = null; f.hidden = true; aplica(); dimensiune(); }), bt('Izolează', () => { izoleaza(new Set(n.set), n.nume); }), bt('Centrează', () => incadreaza(n.toate, null, 1.05)), ...butoaneParti(n.id)), el('h3', {textContent: 'Părți'}), el('div', {className: 'parti'}, ...li)); f.scrollTop = 0; aplica(); dimensiune();
}

/* ---------- panouri ---------- */
function panou(n) {
  const deschis = $('panou').classList.contains('des') && $('t-' + n)?.getAttribute('aria-selected') === 'true'; const arat = n && !(mobil.matches && deschis);
  if (n || mobil.matches) document.querySelectorAll('#file button').forEach(b => b.setAttribute('aria-selected', !!arat && b.dataset.f === n)); if (n) document.querySelectorAll('#panou>section').forEach(s => s.hidden = s.id !== 'p-' + n);
  $('panou').classList.toggle('des', !!arat); if (arat && mobil.matches && st.sel) { st.sel = null; $('fisa').hidden = true; aplica(); } dimensiune(); if (n === 'cauta' && !mobil.matches) $('q').focus();
}
$('file').addEventListener('click', e => { const b = e.target.closest('button'); if (b) panou(b.dataset.f); });
$('file').addEventListener('keydown', e => { const d = {ArrowRight: 1, ArrowLeft: -1}[e.key]; if (!d) return; const b = [...$('file').children], i = (b.indexOf(document.activeElement) + d + b.length) % b.length; b[i].focus(); });

const deschise = new Set(['encefal']);
function comuta(l) { if (l.length && l.every(s => s.tot)) st.det.add(l[0].g); if (l.length && l.every(s => s.ans?.ad?.includes(s.g))) st.det.add(l[0].ans.k); l.some(inVedere) ? ascunde(l) : (arata(l), st.nod = null, dupaSchimbare()); }
function rand(cheie, nume, l, info) { // un rând din listă: comutator, nume, câte se văd
  const v = l.filter(inVedere).length, on = v === 0 ? 'false' : v === l.length || l.every(s => inVedere(s) || !emisfera(s)) ? 'true' : 'mixed', des = deschise.has(cheie);
  const c = el('button', {type: 'button', className: 'com', role: 'switch', ariaChecked: String(v > 0), ariaLabel: (v ? 'Ascunde ' : 'Arată ') + nume, onclick: () => comuta(l)}, el('span')); c.dataset.s = on; c.style.setProperty('--cul', l[0] ? culoare(l[0]) : '#74e6d3');
  const d = el('button', {type: 'button', className: 'des', ariaExpanded: String(des), onclick: () => { des ? deschise.delete(cheie) : deschise.add(cheie); arbore(); }}, el('span', {textContent: nume}), el('small', {textContent: v && v < l.length ? v + '/' + l.length : l.length})); c.dataset.k = 'c' + cheie; d.dataset.k = 'd' + cheie; return el('div', {className: 'cap' + (v ? '' : ' st')}, c, d);
}
function ramura(n, nivel) {
  const box = el('div', {className: 'ram n' + nivel}, rand(n.id, n.nume, n.toate)); if (!deschise.has(n.id)) return box; const q = el('div', {className: 'sub'}); box.append(q);
  if (n.toate.length) { const o = el('input', {type: 'range', min: 5, max: 100, value: Math.round(opac(n.toate.find(inVedere) || n.toate[0]) * 100), ariaLabel: 'Opacitate ' + n.nume, oninput: e => { n.toate.forEach(s => st.ops.set(s.id, e.target.value / 100)); aplica(); }}); q.append(el('label', {className: 'opac'}, 'Opacitate', o)); }
  const bp = butoaneParti(n.id); if (bp.length) q.append(el('div', {className: 'butoane'}, ...bp));
  n.copii.forEach(c => q.append(ramura(c, nivel + 1)));
  if (n.ale.length) q.append(el('ul', {className: 'lista'}, ...n.ale.map(s => { const v = inVedere(s), c = el('button', {type: 'button', className: 'com', role: 'switch', ariaChecked: String(v), ariaLabel: (v ? 'Ascunde ' : 'Arată ') + numeComplet(s), onclick: () => comuta([s])}, el('span')); c.dataset.s = String(v); c.dataset.k = 's' + s.id; c.style.setProperty('--cul', culoare(s)); return el('li', {}, c, el('button', {type: 'button', className: 'nm' + (v ? '' : ' st'), textContent: numeComplet(s), onclick: () => selecteaza(s)})); })));
  return box;
}
function arbore() {
  const foc = document.activeElement?.dataset?.k, P = $('p-straturi'), sus = P.scrollTop, sus2 = $('panou').scrollTop;
  $('culori').querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.n === String(+st.nat)))); $('emisfere').querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.e === st.emi)); $('b-lim').setAttribute('aria-pressed', st.limite); $('b-nume').setAttribute('aria-pressed', st.nume);
  $('arbore').replaceChildren(...RADACINI.map(n => ramura(n, 0))); P.scrollTop = sus; $('panou').scrollTop = sus2;
  if (foc) document.querySelector(`[data-k="${CSS.escape(foc)}"]`)?.focus({preventScroll: true});
}
$('b-lim').onclick = () => { st.limite = !st.limite; arbore(); aplica(); }; $('b-nume').onclick = () => { st.nume = !st.nume; arbore(); aplica(); };
$('b-tot').onclick = () => readu(true); $('b-inapoi').onclick = () => readu(false); $('b-reset').onclick = () => { st.sec.ax = ''; st.nat = true; vedere(st.baza); };
const CIFRE = [['Arii', /^cx/], ['Nuclei', /^(bg|am|hp|th|hy|di|bn|cn|cbn)$/], ['Căi', /^(w.|mw)$/], ['Nervi', /^(nc|p.|sy)$/], ['Vase', /^(ar|vn)$/]];
function contor() { let n = 0; const c = CIFRE.map(() => 0); for (const s of LISTA) if (vizibil(s) && exista(s)) { n++; CIFRE.forEach(([, r], i) => r.test(s.g) && c[i]++); } $('cifre').replaceChildren(...CIFRE.map(([t], i) => el('div', {}, el('dt', {textContent: t}), el('dd', {textContent: c[i], className: c[i] ? '' : 'z'})))); $('nr-viz').textContent = n.toLocaleString('ro'); $('nr-tot').textContent = LISTA.length.toLocaleString('ro'); }

/* ---------- etichete cu nume lângă structuri ---------- */
let ETI = []; const SVGN = 'http://www.w3.org/2000/svg';
/* Etichetele nucleilor talamici folosesc prescurtările din manuale; numele întreg este în fișă. */
const TALAMIC = [['pars-magnocellularis', 'VA magnocelular'], ['ventralis-anterior', 'VA'], ['lateralis-pars-anterior', 'VL anterior'], ['lateralis-pars-posterior', 'VL posterior'], ['posterolateralis', 'VPL'], ['posteromedialis', 'VPM'], ['pars-lateralis', 'MD lateral'], ['pars-medialis', 'MD medial'], ['lateralis-posterior', 'LP'], ['lateralis-dorsalis', 'LD'], ['pulvinaris-anterior', 'Pulvinar anterior'], ['pulvinaris-inferior', 'Pulvinar inferior'], ['pulvinaris-lateralis', 'Pulvinar lateral'], ['pulvinaris-medialis', 'Pulvinar medial'], ['geniculatum-laterale', 'Geniculat lateral'], ['geniculatum-mediale', 'Geniculat medial']];
const PRESCURTAT = {'nucleus-nervi-oculomotorii': 'Oculomotor (III)', 'nucleus-accessorius-nervi-oculomotorii': 'Edinger-Westphal', 'nucleus-nervi-trochlearis': 'Trohlear (IV)', 'nucleus-nervi-abducentis': 'Abducens (VI)', 'nucleus-nervi-facialis': 'Facial motor (VII)', 'nucleus-salivatorius-superior': 'Salivator sup. (VII)', 'nucleus-salivatorius-inferior': 'Salivator inf. (IX)', 'nuclei-vestibulares': 'Vestibulari (VIII)', 'nucleus-cochlearis-anterior': 'Cohlear ventral', 'nucleus-cochlearis-posterior': 'Cohlear dorsal', 'nucleus-tractus-solitarii': 'Tractul solitar', 'nucleus-ambiguus': 'Ambiguu (IX-XI)', 'nucleus-dorsalis-nervi-vagi': 'Dorsal al vagului', 'nucleus-nervi-hypoglossi': 'Hipoglos (XII)', 'nucleus-nervi-accessorii': 'Accesor (XI)', 'nuclei-sensorii-nervi-trigemini': 'Trigemen senzitiv', 'nucleus-motorius-nervi-trigemini': 'Trigemen motor',
  'substantia-nigra': 'Substanța neagră', 'nucleus-ruber': 'Nucleul roșu', 'nucleus-olivaris-inferior': 'Oliva inferioară', 'nucleus-olivaris-superior': 'Oliva superioară', 'nucleus-raphes-dorsalis': 'Rafeu dorsal', 'nucleus-raphes-medianus': 'Rafeu median', 'nucleus-tegmentalis-laterodorsalis': 'Laterodorsal', 'nuclei-parabrachiales': 'Parabrahiali', 'formatio-reticularis-pontis-pars-oralis': 'Reticulată pontină', 'formatio-reticularis-pontis-pars-caudalis': 'Reticulată pontină inf.', 'formatio-reticularis-mesencephali': 'Reticulată mezencef.', 'formatio-reticularis-medullae-oblongatae': 'Reticulată bulbară', 'nucleus-gracilis': 'Gracil', 'nucleus-cuneatus': 'Cuneat', 'area-pretectalis': 'Pretectală',
  'nervus-opticus-ii': 'Optic (II)', 'nervus-oculomotorius-iii': 'Oculomotor (III)', 'nervus-trochlearis-iv': 'Trohlear (IV)', 'nervus-trigeminus-v': 'Trigemen (V)', 'nervus-abducens-vi': 'Abducens (VI)', 'nervus-facialis-vii': 'Facial (VII)', 'nervus-vestibulocochlearis-viii': 'Vestibulocohlear', 'nervus-glossopharyngeus-ix': 'Glosofaringian (IX)', 'nervus-vagus-x': 'Vag (X)', 'nervus-accessorius-xi': 'Accesor (XI)', 'nervus-hypoglossus-xii': 'Hipoglos (XII)', 'radix-sensoria-nervi-trigemini': 'V, răd. senzitivă', 'radix-motoria-nervi-trigemini': 'V, răd. motorie',
  'arteria-carotis-interna': 'Carotidă internă', 'arteria-cerebri-anterior-pars-precommunicalis': 'Cerebrală ant. (A1)', 'arteria-communicans-anterior': 'Comunicantă ant.', 'arteria-communicans-posterior': 'Comunicantă post.', 'arteria-cerebri-media-pars-sphenoidalis': 'Cerebrală mijlocie', 'arteria-cerebri-posterior': 'Cerebrală post.', 'arteria-basilaris': 'Bazilară', 'arteria-vertebralis': 'Vertebrală', 'arteria-superior-cerebelli': 'Cerebeloasă sup.', 'arteria-inferior-anterior-cerebelli': 'AICA', 'arteria-inferior-posterior-cerebelli': 'PICA', 'arteria-pericallosa': 'Pericaloasă',
  'gyrus-cinguli-totus': 'Girus cingular', 'cingulum-pars-frontoparietalis': 'Cingulum', 'commissura-fornicis': 'Comisura fornix', 'nucleus-anteroventralis-thalami': 'Nucleu ant. talamic', 'tractus-mammillothalamicus': 'Tract mamilotalamic', 'corpus-mammillare': 'Corp mamilar', 'corpus-amygdaloideum': 'Amigdala', 'lamina-medullaris-interna-thalami': 'Lama medulară', 'substantia-alba-hemispherii-cerebri': 'Substanța albă', 'pontes-grisei-caudolenticulares': 'Punți cenușii', 'musculus-rectus-superior': 'Drept superior', 'musculus-rectus-inferior': 'Drept inferior', 'musculus-rectus-medialis': 'Drept medial', 'musculus-rectus-lateralis': 'Drept lateral', 'musculus-obliquus-superior': 'Oblic superior', 'musculus-obliquus-inferior': 'Oblic inferior', 'musculus-levator-palpebrae-superioris': 'Ridicător pleoapă', 'discus-intervertebralis-t12-l1': 'Disc T12-L1', 'discus-intervertebralis-l1-l2': 'Disc L1-L2', 'discus-intervertebralis-l2-l3': 'Disc L2-L3', 'discus-intervertebralis-l3-l4': 'Disc L3-L4', 'discus-intervertebralis-l4-l5': 'Disc L4-L5', 'discus-intervertebralis-l5-s1': 'Disc L5-S1', 'lobulus-viia-crus-i-cerebelli': 'Crus I (VIIA)', 'lobulus-viia-crus-ii-cerebelli': 'Crus II (VIIA)', 'fasciculus-longitudinalis-superior': 'Long. superior', 'fasciculus-longitudinalis-inferior': 'Long. inferior', 'fasciculus-occipitofrontalis-inferior': 'Fronto-occipital inf.', 'tractus-corticopontini': 'Corticopontine', 'pedunculus-cerebellaris-medius': 'Peduncul cerebelos', 'capsula-interna-crus-anterius-massa-alba': 'Capsula, br. ant.', 'capsula-interna-genu-massa-alba': 'Capsula, genunchi', 'capsula-interna-crus-posterius-massa-alba': 'Capsula, br. post.', 'capsula-interna-pars-retrolentiformis-massa-alba': 'Retrolenticular', 'corona-radiata-anterior-massa-alba': 'Coroana ant.', 'corona-radiata-superior-massa-alba': 'Coroana radiată', 'corona-radiata-posterior-massa-alba': 'Coroana post.', 'fasciculus-longitudinalis-superior-et-arcuatus-massa-alba': 'Long. superior', 'fasciculus-uncinatus-massa-alba': 'Uncinat', 'commissura-anterior-tota': 'Comisura anterioară', 'nucleus-interstitialis-striae-terminalis': 'Patul striei terminale', 'substantia-grisea-centralis': 'Periapeductal', 'area-tegmentalis-ventralis': 'Aria tegm. ventrală', 'globus-pallidus-lateralis': 'Palid lateral', 'globus-pallidus-medialis': 'Palid medial', 'nuclei-cholinergici-prosencephali-basalis': 'Nucleul bazal', 'nucleus-tegmentalis-pedunculopontinus': 'Pedunculopontin', 'plexus-choroideus-ventriculi-lateralis': 'Plex coroid', 'ventriculus-quartus': 'Ventricul IV', 'ventriculus-tertius': 'Ventricul III', 'cornu-ammonis-regio-i': 'CA1', 'cornu-ammonis-regio-ii-et-iii': 'CA2-CA3', 'cornu-ammonis-regio-iv': 'CA4 (hil)', 'cauda-hippocampi': 'Coada', 'fimbria-hippocampi': 'Fimbria', 'area-transitionis-hippocampoamygdaloidea': 'Tranziție spre amigdală', 'gyrus-parahippocampalis': 'Parahipocampal', 'segmentum-medullae-spinalis-cervicale-c6': 'Segment C6', 'fossa-interpeduncularis': 'Fosa interped.', 'basis-pedunculi': 'Picior peduncular', 'decussatio-pyramidum': 'Decusație', 'pyramis-medullae-oblongatae': 'Piramidă', 'oliva': 'Olivă', 'lamina-tecti-mesencephali': 'Coliculii', 'striae-medullares-ventriculi-quarti': 'Strii medulare', 'eminentia-medialis': 'Emin. medială', 'colliculus-facialis': 'Colicul facial', 'trigonum-nervi-hypoglossi': 'Trigon XII', 'trigonum-nervi-vagi': 'Trigon X', 'tuberculum-gracile': 'Tub. gracil', 'tuberculum-cuneatum': 'Tub. cuneat', 'tuberculum-trigeminale': 'Tub. trigeminal', 'radices-anteriores-nervorum-spinalium': 'Rădăcini ant.', 'radices-posteriores-nervorum-spinalium': 'Rădăcini post.', 'ganglia-spinalia': 'Ganglion spinal', 'ligamentum-denticulatum': 'Ligament dințat', 'nucleus-amygdalae-lateralis': 'Lateral', 'nucleus-amygdalae-basalis-lateralis': 'Bazolateral', 'nucleus-amygdalae-basalis-medialis': 'Bazomedial', 'nucleus-amygdalae-paralaminaris': 'Paralaminar', 'nucleus-amygdalae-centralis': 'Central', 'nucleus-amygdalae-medialis': 'Medial', 'nucleus-amygdalae-corticalis': 'Cortical', 'area-transitionis-corticoamygdaloidea': 'Tranziție spre cortex', 'area-amygdaloidea-anterior': 'Aria anterioară'};
/* Codurile consacrate, scrise pe structură când numele întreg nu încape */
const COD = [[/^nucleus-preopticus-med/, 'MPO'], [/^nucleus-suprachiasm/, 'SCh'], [/^nucleus-supraopticus/, 'SO'], [/^nucleus-paraventricularis-hyp/, 'PVN'], [/^area-hypothalamica-anterior/, 'AH'], [/^area-hypothalamica-lat/, 'LH'], [/^nucleus-arcuatus-hyp/, 'Arc'], [/^nucleus-ventromedialis-hyp/, 'VMH'], [/^nucleus-dorsomedialis-hyp/, 'DMH'], [/^nucleus-tuberomam/, 'TM'], [/^nucleus-posterior-hyp/, 'PH'], [/^corpus-mammillare/, 'CMam'],
  [/^nucleus-anteroventralis/, 'AV'], [/^nucleus-mediodorsalis.*medialis-[sd]$/, 'MDm'], [/^nucleus-mediodorsalis/, 'MDl'], [/^nucleus-centromed/, 'CM'], [/^nucleus-parafasc/, 'Pf'], [/^nucleus-lateralis-post/, 'LP'], [/^nucleus-lateralis-dors/, 'LD'], [/^nucleus-pulvinaris-ant/, 'PuA'], [/^nucleus-pulvinaris-inf/, 'PuI'], [/^nucleus-pulvinaris-lat/, 'PuL'], [/^nucleus-pulvinaris-med/, 'PuM'], [/^nucleus-ventralis-lateralis-pars-ant/, 'VLa'], [/^nucleus-ventralis-lateralis/, 'VLp'], [/^corpus-geniculatum-lat/, 'CGL'], [/^corpus-geniculatum-med/, 'CGM'],
  [/^nucleus-amygdalae-lat/, 'La'], [/^nucleus-amygdalae-basalis-lat/, 'BL'], [/^nucleus-amygdalae-basalis-med/, 'BM'], [/^nucleus-amygdalae-cent/, 'Ce'], [/^nucleus-amygdalae-med/, 'Me'], [/^nucleus-amygdalae-cort/, 'Co'], [/^nucleus-amygdalae-paral/, 'PL'], [/^area-amygdaloidea-ant/, 'AAA'], [/^area-transitionis-cortico/, 'CAT'], [/^subiculum/, 'Sub'], [/^presub/, 'PrS'], [/^parasub/, 'PaS'], [/^gyrus-dentatus/, 'GD'], [/^cornu-ammonis-regio-iv/, 'CA4'], [/^cornu-ammonis-regio-ii/, 'CA2-3']];
const numeEticheta = s => PRESCURTAT[s.id.replace(/-[sdv]$/, '')] ? PRESCURTAT[s.id.replace(/-[sdv]$/, '')] : s.g !== 'th' ? scurt(mobil.matches ? s.ro.replace(/^Girus (?=(frontal|temporal|supramarginal|parahipocampic|occipital)[a-z]* ?)/, '') : s.ro) : TALAMIC.find(([k]) => s.id.includes(k))?.[1] || scurt(s.ro.replace(/^Nucleu (?=[a-z])/, ''));
const scurt = t => (t = t.replace(/\s*\(.*?\)/g, '').replace(/^Nucleul (hipotalamic )?/, '').replace(/^Aria hipotalamică /, 'Aria ').replace(/^Substanța albă a cerebelului$/, 'Arborele vieții').replace(/^(Nerv interosos .*) al antebrațului$/, '$1'), t[0].toUpperCase() + t.slice(1));
function ancora(s) { // punctul de pe structură de care se leagă eticheta
  if (st.anc?.[s.id]) return {p: new THREE.Vector3(...st.anc[s.id])}; if (s.anc) return s.anc; if (s.gir && s.virt) return s.fata.m ? s.anc = ancora(s.fata) : ancora(s.fata); const c = new THREE.Vector3(s.b[0] + s.b[3] / 2, s.b[1] + s.b[4] / 2, s.b[2] + s.b[5] / 2), g = !st.repere?.includes(s.id) && s.m?.geometry; if (!g) return {p: c}; const P = g.attributes.position.array, N = g.attributes.normal, A = g.attributes.ao; let b = 1e9, k = 0;
  const q = c.clone(); if (A) { const f = LISTA.filter(x => x.g.slice(0, 2) === s.g.slice(0, 2)), K = f.reduce((v, x) => v.add(new THREE.Vector3(x.b[0] + x.b[3] / 2, x.b[1] + x.b[4] / 2, x.b[2] + x.b[5] / 2)), new THREE.Vector3()).divideScalar(f.length); q.sub(K).multiplyScalar(1.7).add(K); }
  if (s.ln) q.x += s.b[3] * .3;
  for (let i = 0; i < P.length / 3; i++) { const d = (P[i * 3] - q.x) ** 2 + (P[i * 3 + 1] - q.y) ** 2 + (P[i * 3 + 2] - q.z) ** 2 + (A && A.getX(i) < .75 ? 400 : 0); if (d < b) { b = d; k = i; } }
  return s.anc = {p: A ? new THREE.Vector3(P[k * 3], P[k * 3 + 1], P[k * 3 + 2]) : new THREE.Vector3(P[k * 3], P[k * 3 + 1], P[k * 3 + 2]).lerp(c, s.ln ? 0 : .5), n: A && N ? new THREE.Vector3(N.getX(k), N.getY(k), N.getZ(k)) : null};
}
/* Pe secțiune eticheta se leagă de structura tăiată: punctul din interiorul ei cel mai apropiat de centrul petei. Petele sub 1 mm² nu se numesc. */
function ancoreFelie(F) {
  const ver = remT.gata + st.emi; if (F.anc && F.ancV === ver) return F.anc; const T = new Map(), [a, b] = AXE[F.ax], {w} = F, m0 = -CUTIE[0][0] / .2, d = F.d.map((n, k) => a || st.emi === 'sd' || (k % w >= m0) === (st.emi === 'd') ? REM[n] : 0); F.anc = new Map(); F.ancV = ver;
  d.forEach((n, k) => { if (!n) return; let t = T.get(n); if (!t) T.set(n, t = [0, 0, 0, 1e9, 0]); t[0]++; t[1] += k % w; t[2] += k / w | 0; });
  d.forEach((n, k) => { if (!n) return; const t = T.get(n), q = (k % w - t[1] / t[0]) ** 2 + ((k / w | 0) - t[2] / t[0]) ** 2; if (q < t[3]) { t[3] = q; t[4] = k; } });
  T.forEach((t, n) => { if (t[0] < 25) return; const c = [0, 0, 0]; c['xyz'.indexOf(F.ax)] = F.v; c[a] = CUTIE[a][0] + .2 * (t[4] % w); c[b] = CUTIE[b][1] - .2 * (t[4] / w | 0); F.anc.set(n, {p: new THREE.Vector3(...c).applyMatrix4(Tm), n: null, aria: t[0], y: t[4] / w | 0}); });
  return F.anc;
}
/* Numele structurilor profunde de pe felie. Perechile se numesc o singură dată, pe rând în stânga și în dreapta, ca numele să nu se înghesuie. */
function numeFelie(pe) {
  const l = [...pe].map(([n, a]) => [LISTA[n - 1] || INTREGI[n - 1 - LISTA.length], a]).filter(([s]) => s && (ADANC.has(s.g) || s.id === 'fornix-totus' || inMasa(s) && !LOBARA.test(s.id) || s.g === 'cbl' && !s.virt)), G = new Map(), tel = mobil.matches || secIngusta(panouLiber());
  for (const x of l) { const k = x[0].id.replace(/-[sdv]$/, ''); G.has(k) ? G.get(k).push(x) : G.set(k, [x]); }
  const O = [...G.values()].sort((a, b) => Math.max(...b.map(x => x[1].aria)) - Math.max(...a.map(x => x[1].aria))), alb = O.filter(q => inMasa(q[0][0])).slice(0, tel ? 6 : 11);
  const v = O.filter(q => !inMasa(q[0][0])).slice(0, (tel ? 13 : 24) - Math.max(alb.length, tel ? 3 : 4)).concat(alb).sort((a, b) => a[0][1].y - b[0][1].y); let i = 0;
  return v.map(q => q.length < 2 || st.sec.ax === 'x' ? q[0][0] : (q.find(x => x[0].s === (i++ % 2 ? 's' : 'd')) || q[0])[0]);
}
/* Când explorezi liber, primesc nume structurile care ocupă cel mai mult din ecran. După ce imaginea se oprește, scena se desenează o dată foarte mic, cu câte o culoare-cod pentru fiecare structură, și se numără pixelii. */
let LIB = [], libVechi = true, tMut = 0; const ID_STRAT = 3, TINTA = new THREE.WebGLRenderTarget(1, 1), camId = cam.clone(false), negru = new THREE.MeshBasicMaterial({color: 0, side: THREE.DoubleSide});
const liber = () => st.nume && !st.etSec && !st.etFibre && !inMaduva() && (!st.sec.ax || !st.sec.et), inFereastra = () => st.fer != null && st.sec.ax === 'x' && Math.abs(st.sec.v.x - st.fer) < 1.5;
const masor = document.createElement('canvas').getContext('2d'), latime = t => { masor.font = `600 ${mobil.matches ? 12 : 13.5}px ${getComputedStyle(document.body).fontFamily}`; return masor.measureText(t).width; };
function numeLiber() {
  const W = Math.ceil(innerWidth / 4), H = Math.ceil(innerHeight / 4), sch = [], pune = (m, M) => { sch.push([m, m.material]); m.material = M; m.layers.enable(ID_STRAT); };
  for (const s of LISTA) if (s.m?.isMesh && s.m.visible && (s._o ?? 1) > .5 && s.g !== 'tg' && (!st.iso || st.iso.has(s.id))) { s.mid ??= new THREE.MeshBasicMaterial({side: THREE.DoubleSide, toneMapped: false, color: new THREE.Color().setRGB((s.nr & 255) / 255, (s.nr >> 8) / 255, 0, THREE.LinearSRGBColorSpace)}); s.mid.clippingPlanes = s.m.material.clippingPlanes; pune(s.m, s.mid); }
  taieturi().concat(felie?.visible && !inFereastra() ? [felie] : []).forEach(m => pune(m, negru)); TINTA.setSize(W, H); camId.copy(cam, false); camId.layers.set(ID_STRAT);
  const c0 = R.getClearColor(new THREE.Color()).clone(), a0 = R.getClearAlpha(), B = new Uint8Array(W * H * 4); R.setClearColor(0, 0); R.setRenderTarget(TINTA); R.clear(); R.render(scena, camId); R.readRenderTargetPixels(TINTA, 0, 0, W, H, B); R.setRenderTarget(null); R.setClearColor(c0, a0);
  sch.forEach(([m, M]) => { m.material = M; m.layers.disable(ID_STRAT); });
  const z = panouLiber(), xm = innerWidth / 2 + z.x, ym = innerHeight / 2 - z.y, x0 = (xm - z.w / 2) / 4, x1 = (xm + z.w / 2) / 4, y0 = (ym - z.h / 2) / 4, y1 = (ym + z.h / 2) / 4, N = new Int32Array(W * H), G = new Map();
  for (let k = 0; k < W * H; k++) { const x = k % W, y = H - 1 - (k / W | 0), s = LISTA[B[k * 4] + B[k * 4 + 1] * 256 - 1]; if (!s || x < x0 || x > x1 || y < y0 || y > y1) continue; let r = s.ans && !s.ans.supr ? inIntreg(s) : girus(s); if (st.nod) { if (!st.nod.set.has(s.id) || unit(s)) continue; } else if (st.et && !st.et(r)) { if (!st.et(s)) continue; r = s; } let g = G.get(r); if (!g) G.set(r, g = {s: r, n: 0, x: 0, y: 0, i: G.size + 1, k: -1, d: 1e9, r: 0, kr: 0}); N[k] = g.i; g.n++; g.x += x; g.y += k / W | 0; }
  const O = [...G.values()], min = (x1 - x0) * (y1 - y0) * (st.mici && st.et ? .0004 : .004), mg = (x1 - x0) * (mobil.matches ? .32 : .2); // punctul se caută spre mijloc, ca să nu cadă sub nume
  for (let k = W; k < W * (H - 1); k++) { const i = N[k]; if (!i || N[k - 1] !== i || N[k + 1] !== i || N[k - W] !== i || N[k + W] !== i) continue; const g = O[i - 1], x = k % W, d = (x - g.x / g.n) ** 2 + ((k / W | 0) - g.y / g.n) ** 2 + 12 * Math.max(0, x0 + mg - x, x - x1 + mg) ** 2; if (d < g.d) { g.d = d; g.k = k; } }
  /* unde încape numele: cel mai lung șir orizontal de pixeli ai structurii care are tot structura și pe rândurile vecine */
  for (let y = 2; y < H - 2; y++) for (let x = 1, a = -1, id = 0; x <= W; x++) { const k = y * W + x, i = x < W ? N[k] : 0, bun = i && N[k - W] === i && N[k + W] === i && N[k - 2 * W] === i && N[k + 2 * W] === i; if (a >= 0 && (!bun || i !== id)) { const g = O[id - 1], l = x - a, c = Math.abs(y - g.y / g.n) * .35; if (l - c > g.r) { g.r = l - c; g.l = l; g.kr = y * W + (a + x - 1 >> 1); } a = -1; } if (bun && a < 0) { a = x; id = i; } }
  const ad = g => ADANC.has(g.s.g) ? 3 : 1, vazut = new Set(); LIB = O.filter(g => g.k >= 0 && g.n * ad(g) > min).sort((a, b) => b.n * ad(b) - a.n * ad(a)).filter(g => { const c = g.s.id.replace(/-[sd]$/, ''); return !vazut.has(c) && vazut.add(c); }).slice(0, st.et || st.nod ? 40 : mobil.matches ? 11 : 18);
  LIB.forEach(g => { const c = COD.find(a => a[0].test(g.s.id))?.[1], n = g.l * 4 - 8; g.pe = n > latime(numeEticheta(g.s)) || !!c && n > latime(c) && (g.cod = c); if (g.pe) g.k = g.kr; }); let mg_ = mobil.matches ? st.mici ? 16 : 12 : 26; LIB = LIB.filter(g => g.pe || mg_-- > 0);
  LIB = LIB.map(g => { raza.setFromCamera(new THREE.Vector2((g.k % W + .5) / W * 2 - 1, ((g.k / W | 0) + .5) / H * 2 - 1), cam); const q = raza.intersectObjects((g.s.virt || g.s.parti ? LISTA.filter(s => s.m?.visible && (s === g.s || inIntreg(s) === g.s || girus(s) === g.s)) : [g.s]).map(s => s.m).filter(Boolean), false)[0]; return q && {s: g.s, p: q.point.clone(), pe: g.pe, cod: g.cod}; }).filter(Boolean);
  if (st.repere && (st.sec.ax === 'x' || !st.sec.ax && st.anc) && !st.nod) LIB.push(...(mobil.matches ? st.repere.slice(0, 14) : st.repere).map(i => S.get(i)).filter(s => !LIB.some(e => e.s === s)).map(s => ({s, p: ancora(s).p, rep: true})));
}
/* Numele alese pentru o imagine nu mai sunt sigure după ce modelul se rotește: structura poate trece în spatele alteia. Peste ~7° ele dispar și se aleg din nou când imaginea se oprește. */
const CAM_LIB = new THREE.Quaternion(); let ascunseE = false;
function numeInMers() { const a = liber() && libVechi && LIB.length > 0 && cam.quaternion.angleTo(CAM_LIB) > .12; if (a !== ascunseE) { ascunseE = a; $('nume').classList.toggle('misca', a); $('linii').classList.toggle('misca', a); } }
let cheieE = '';
function alegeEtichete() {
  const lib = liber(); if (lib) { libVechi = true; LIB = LIB.filter(e => e.rep || vizibil(e.s) || e.s.virt); } else LIB = [];
  scrieEtichete(lib);
}
function scrieEtichete(lib) {
  let l = lib ? LIB.map(e => e.s) : []; if (st.nume && !lib) { if (st.nod) l = st.nod.toate.filter(s => vizibil(s) && exista(s) && !s.ln && !unit(s)); else if (st.et) l = LISTA.filter(s => s.m && vizibil(s) && exista(s) && (st.etFibre ? s.ln : !s.ln) && st.et(s)); if (st.etFibre && !st.nod) l = [...new Set(l.map(inIntreg))]; else l = [...new Set(l.map(girus))]; if (!st.nod && st.repere && st.sec.ax === 'x') l = l.concat(st.repere.map(i => S.get(i))); }
  const dif = difera() && st.nume && !st.et && !st.nod && !st.iso, pe = (st.etSec || dif) && !st.nod && st.sec.ax && st.sec.ax !== 'c' ? finA && st.sec.taiat === st.sec.ax ? ancoreFelie(finA) : new Map() : null; if (dif) l = numeFelie(pe); else if (pe) l = l.filter(s => pe.has(s.nr));
  const max = mobil.matches ? 14 : 24; if (!dif && !lib && l.length > max) l = l.map(s => [s, s.b[3] * s.b[4] * s.b[5]]).sort((a, b) => b[1] - a[1]).slice(0, max).map(x => x[0]); if (!dif && !lib) l = l.filter(s => (s.m || s.virt) && opac(s) > .15 || st.repere?.includes(s.id));
  const med = st.nume && inMaduva() && MAD.fata.visible && !st.nod ? eticheteMaduva() : null; if (med) l = med.map(e => e.s); $('mad-cap').hidden = !med; const ing = !!med && !mobil.matches && panouLiber().w < 480; $('mad-cap').className = ing ? 'ing' : '';
  const ch = (lib ? LIB.map(e => e.p.toArray().map(Math.round) + (e.pe ? 'p' : '')).join() : '') + (med ? 'c' + ing + MAD.i + semne() : pe ? st.sec.ax + st.sec.vt : '') + l.map(s => s.id).join(); if (ch === cheieE) return; cheieE = ch; const sv = $('linii'); sv.replaceChildren();
  $('nume').replaceChildren(...(ETI = l.map((s, i) => { const M = med && med[i], b = bt(M ? NUMET[M.k] : lib && LIB[i].cod || numeEticheta(s), () => selecteaza(s, false)), g = document.createElementNS(SVGN, 'polyline'), c = document.createElementNS(SVGN, 'circle'); c.setAttribute('r', 2.5); sv.append(g, c); b.title = numeComplet(s); b.style.setProperty('--cul', culoare(s)); if (M) { b.className = 'med ' + (ing ? 'ing ' : '') + (M.sen ? 'sen' : 'mot'); g.setAttribute('class', M.sen ? 'sen' : 'mot'); } if (lib && LIB[i].pe) { const h = new THREE.Color(culoare(s)); b.classList.add('pe', .3 * h.r + .59 * h.g + .11 * h.b > .3 && (s.virt || opac(s) > .9) ? 'inchis' : 'deschis'); g.style.visibility = c.style.visibility = 'hidden'; } return {s, b, g, c, l: 0, pe: lib && LIB[i].pe, pefelie: !!pe, anc: M ? {p: M.p, n: null} : lib ? {p: LIB[i].p, n: null} : pe?.get(s.nr), parte: M ? +M.sen : null}; })).map(e => e.b)); ETI.forEach(e => { e.w = e.b.offsetWidth; e.h = e.b.offsetHeight; });
}
const pv = new THREE.Vector3(), pn = new THREE.Vector3();
function coloaneMaduva(col, x0, x1, y0, y1, cx, z) { // numele stau pe margini, ca într-o planșă: motor la stânga, senzorial la dreapta
  const cap = $('mad-cap').children, culcat = mobil.matches && innerHeight < 481, lat = Math.min((x1 - x0) / 2, culcat ? innerWidth / 2 - 208 : mobil.matches ? 999 : 430); x0 = cx - lat; x1 = cx + lat; if (culcat) { y0 = 50; y1 = innerHeight - $('file').offsetHeight - 30; } // butoanele din colțul de jos rămân libere
  col.forEach((l, d) => {
    l.sort((a, b) => a.y - b.y); const hs = l.reduce((t, e) => t + e.h, 0), G = Math.max(1, Math.min(mobil.matches ? 5 : 7, (y1 + 14 - y0 - cap[d].offsetHeight - 8 - hs) / Math.max(1, l.length))), H = l.reduce((t, e) => t + e.h + G, 0), hc = cap[d].offsetHeight + 8, mij = l.reduce((t, e) => t + e.y, 0) / Math.max(1, l.length); let y = Math.max(y0 + hc, Math.min(y1 + 14 - H, mij - H / 2)); cap[d].style.transform = `translate(${Math.round(d ? x1 - cap[d].offsetWidth : x0)}px,${Math.round(y - hc)}px)`;
    for (const e of l) { const yy = y + e.h / 2, xe = d ? x1 - e.w : x0 + e.w; e.b.style.transform = `translate(${Math.round(d ? xe : x0)}px,${Math.round(y)}px)`; e.g.setAttribute('points', `${xe + (d ? -3 : 3)},${yy} ${xe + (d ? -10 : 10)},${yy} ${e.x.toFixed(1)},${e.y.toFixed(1)}`); e.c.setAttribute('cx', e.x.toFixed(1)); e.c.setAttribute('cy', e.y.toFixed(1)); y += e.h + G; }
  });
}
/* Fereastră îngustă, cu panouri în ambele părți: numele de pe secțiune stau pe rânduri deasupra și dedesubtul imaginii, ca să nu o acopere. */
const secIngusta = z => !mobil.matches && st.sec.ax && st.sec.ax !== 'c' && z.w < 480;
function randuriSectiune(viz, x0, x1, y0, y1, oc) {
  const d = st.sec, [a, b] = AXE[d.ax], Y = [0, 1, 2, 3].map(k => { const c = [0, 0, 0]; c['xyz'.indexOf(d.ax)] = d.v[d.ax]; c[a] = CUTIE[a][k & 1]; c[b] = CUTIE[b][k >> 1]; return (1 - pv.set(...c).applyMatrix4(Tm).project(cam).y) / 2 * innerHeight; });
  viz.sort((p, q) => p.y - q.y); const m = viz.length + 1 >> 1;
  [viz.slice(0, m), viz.slice(m).reverse()].forEach((l, jos) => {
    const R = []; let r = null; for (const e of l) { if (!r || r.w + e.w + 6 > x1 - x0) R.push(r = {w: -6, e: []}); r.e.push(e); r.w += e.w + 6; }
    if (jos) y1 = Math.min(y1, 22 + Math.min(...oc.filter(o => o.x < x1 && o.x + o.w > x0).map(o => o.y - o.h)));
    const H = 28, y = jos ? Math.min(Math.max(...Y) + 18, y1 - 22 - (R.length - 1) * H) : Math.max(Math.min(...Y) - 20, y0 - 10 + R.length * H);
    R.forEach((r, i) => { let x = (x0 + x1 - r.w) / 2; const yy = jos ? y + i * H : y - i * H; for (const e of r.e.sort((p, q) => p.x - q.x)) { e.b.style.transform = `translate(${Math.round(x)}px,${Math.round(yy - 12)}px)`; e.g.setAttribute('points', `${(x + e.w / 2).toFixed(1)},${yy + (jos ? -13 : 13)} ${e.x.toFixed(1)},${e.y.toFixed(1)}`); e.c.setAttribute('cx', e.x.toFixed(1)); e.c.setAttribute('cy', e.y.toFixed(1)); x += e.w + 6; } });
  });
}
/* Butoanele și panourile de peste imagine: numele nu au voie să ajungă sub ele. */
function obstacole() { return ['rapid', 'scara', 'iso-bara', 'asc-bara', ...mobil.matches ? [] : ['p-sectiune', 'fisa']].map(i => $(i)).filter(e => e.offsetWidth).map(e => e.getBoundingClientRect()).map(r => ({e: null, x: r.left - 6, w: r.width + 12, y: (r.top + r.bottom) / 2, h: r.height / 2 + 15})); }
const subButoane = (oc, x, w, y) => oc.find(o => !o.e && x < o.x + o.w && x + w > o.x && Math.abs(y - o.y) < o.h);
function puneEtichete() {
  if (!ETI.length) return; const z = panouLiber(), cx = innerWidth / 2 + z.x, cy = innerHeight / 2 - z.y, x0 = cx - z.w / 2 + 10, x1 = cx + z.w / 2 - 10, y0 = cy - z.h / 2 + (mobil.matches ? 24 : 40), y1 = cy + z.h / 2 - 18, H = mobil.matches ? 25 : 27, viz = []; // sus rămâne loc pentru cuvintele de orientare
  for (const e of ETI) { const a = e.anc || ancora(e.s); pv.copy(a.p); let ok = !e.acop && !(e.pefelie && plan.distanceToPoint(cam.position) > 0); if (a.n) { pn.copy(cam.position).sub(a.p).normalize(); ok = ok && pn.dot(a.n) > .15; } pv.project(cam); ok = ok && pv.z < 1 && Math.abs(pv.x) < 1.2 && Math.abs(pv.y) < 1.2; e.x = (pv.x + 1) / 2 * innerWidth; e.y = (1 - pv.y) / 2 * innerHeight; e.b.hidden = !ok; e.g.style.display = e.c.style.display = ok ? '' : 'none'; if (ok) viz.push(e); }
  const oc = obstacole(), liberL = (e, x, y) => x >= x0 - 7 && x + e.w <= x1 + 7 && !oc.some(o => o.e !== e && x < o.x + o.w && x + e.w > o.x && Math.abs(y - o.y) < o.h);
  for (let i = viz.length - 1; i >= 0; i--) if (viz[i].pe) { const e = viz.splice(i, 1)[0]; if (subButoane(oc, e.x - e.w / 2, e.w, e.y)) { e.b.hidden = true; continue; } oc.push({e, x: e.x - e.w / 2 - 3, w: e.w + 6, y: e.y, h: 21}); e.b.style.transform = `translate(${Math.round(e.x - e.w / 2)}px,${Math.round(e.y - e.h / 2)}px)`; } if (!viz.length) return;
  viz.sort((a, b) => a.x - b.x); const m = viz.length >> 1, med = viz[0]?.parte != null, col = med ? [viz.filter(e => !e.parte), viz.filter(e => e.parte)] : [viz.slice(0, m), viz.slice(m)]; if (med) { coloaneMaduva(col, x0, x1, y0, y1, cx, z); return; } if (!LIB.length && secIngusta(z)) { randuriSectiune(viz, x0 - 6, x1 + 6, y0, y1, oc); return; }
  viz.forEach(e => oc.push({e, x: e.x - 5, w: 10, y: e.y, h: 17})); const pus = [];
  col.forEach((l, d) => { l.sort((a, b) => a.y - b.y); const n = l.length; if (!n) return; let y = Math.max(y0, Math.min(y1 - (n - 1) * H, l.reduce((t, e) => t + e.y, 0) / n - (n - 1) * H / 2)); const h = Math.min(H * 1.5, Math.max(H, (l[n - 1].y - l[0].y) / Math.max(1, n - 1))); if (h > H) y = Math.max(y0, Math.min(y1 - (n - 1) * h, y - (n - 1) * (h - H) / 2));
    const xm = d ? Math.min(x1, Math.max(...l.map(e => e.x)) + Math.min(170, z.w * .3) + 60) : Math.max(x0, Math.min(...l.map(e => e.x)) - Math.min(170, z.w * .3) - 60);
    const Y = l.map((e, i) => y + i * h); if (LIB.length) { l.forEach((e, i) => { Y[i] = Math.max(e.y, i ? Y[i - 1] + H : y0); }); for (let i = n - 1; i >= 0; i--) Y[i] = Math.min(Y[i], i < n - 1 ? Y[i + 1] - H : y1); }
    for (let i = n - 1, lim = 1e9; i >= 0; i--) { const e = l[i], o = subButoane(oc, d ? xm - e.w : xm, e.w, Y[i]); if (o) lim = Math.min(lim, o.y - o.h); if (Y[i] > lim) Y[i] = lim; if (lim < 1e9) lim = Y[i] - H; }
    l.forEach((e, i) => { let st_ = d ? xm - e.w : xm, yy = Y[i];
      /* în spațiu îngust cele două coloane se pot atinge: numele urcă sau coboară până la primul loc liber */
      if (!LIB.length) { const peste = q => pus.some(a => st_ < a.x + a.w + 4 && st_ + e.w + 4 > a.x && Math.abs(q - a.y) < H - 1), ocupat = q => peste(q) || q < y0 || q > y1 || l.some((o, j) => j > i && Math.abs(q - Y[j]) < H - 1) || subButoane(oc, st_, e.w, q); if (peste(yy)) for (let k = 1; k < 160; k++) { const q = [yy - k, yy + k].find(q => !ocupat(q)); if (q !== undefined) { yy = q; break; } } pus.push({x: st_, w: e.w, y: yy}); }
      /* pe ecran îngust eticheta poate cădea chiar peste punctul ei: o mutăm în primul loc liber din jur */
      if (LIB.length && (e.x > st_ - 8 && e.x < st_ + e.w + 8 || !liberL(e, st_, yy))) { const c = [[e.x - 22 - e.w, yy], [st_, yy + 32], [st_, yy - 32], [st_, yy + 60], [st_, yy - 60], [st_, yy + 90], [e.x + 22, yy], ...Array.from({length: 24}, (_, k) => [[st_, yy - 6 * (k + 1)], [st_, yy + 6 * (k + 1)]]).flat().filter(q => q[1] > y0 && q[1] < y1)].find(q => liberL(e, q[0], q[1])); if (c) [st_, yy] = c; } if (LIB.length) oc.push({e, x: st_, w: e.w, y: yy, h: 25});
      const dr = e.x < st_, xe = dr ? st_ : st_ + e.w, k = dr ? xe - 14 : xe + 14; e.b.style.transform = `translate(${Math.round(st_)}px,${Math.round(yy - 12)}px)`; e.g.setAttribute('points', e.x > st_ && e.x < st_ + e.w ? `${e.x.toFixed(1)},${yy + (e.y < yy ? -12 : 12)} ${e.x.toFixed(1)},${e.y.toFixed(1)}` : `${xe + (dr ? -3 : 3)},${yy} ${k},${yy} ${e.x.toFixed(1)},${e.y.toFixed(1)}`); e.c.setAttribute('cx', e.x.toFixed(1)); e.c.setAttribute('cy', e.y.toFixed(1)); }); });
}
/* după ce imaginea se oprește, scoatem etichetele al căror punct este acoperit de altă structură */
let tAc = 0; const razaE = new THREE.Raycaster();
function verificaAcoperite() {
  clearTimeout(tAc); if (!ETI.length) return; tAc = setTimeout(() => {
    const ob = LISTA.filter(s => s.m && s.m.isMesh && s.m.visible && (s._o ?? 1) > .5 && !s.m.material.clippingPlanes).map(s => s.m).concat(taieturi().filter(m => !m.material.clippingPlanes)); let sch = false;
    for (const e of ETI) { const a = e.s.anc; if (!a || e.anc) continue; const d = a.p.clone().sub(cam.position), L = d.length(); razaE.set(cam.position, d.divideScalar(L)); razaE.far = L - 1.5; const h = razaE.intersectObjects(ob, false).some(i => i.object !== (e.s.m || e.s.fata?.m) && (a.n || INVELIS.has(dinLovitura(i)?.g))); if (!!e.acop !== h) { e.acop = h; sch = true; } }
    if (sch) puneEtichete(); }, 220);
}
/* scara grafică, valabilă în planul din centrul imaginii */
let scr = 0; function scara(d) { const mm = d * 2 * Math.tan(cam.fov * Math.PI / 360) / innerHeight; let v = 1; for (const q of [1, 2, 5, 10, 20, 50, 100, 200, 500]) if (q / mm < 130) v = q; const w = Math.round(v / mm); if (w !== scr) { scr = w; $('scara').style.width = w + 'px'; $('scara-t').textContent = v >= 10 ? v / 10 + ' cm' : v + ' mm'; } }

/* Cu o singură emisferă la vedere, planul sagital trece de partea ei și lasă la vedere fața dinspre linia mediană. */
function sagitalaPeEmisfera() { const d = st.sec, dr = st.emi === 'd', v = Math.abs(d.v.x) * (dr ? 1 : -1); if (d.ax !== 'x' || st.emi === 'sd' || v === d.v.x && !!d.inv.x === dr) return false; d.v.x = v; d.inv.x = dr; return true; }
$('emisfere').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; st.emi = b.dataset.e; arbore(); if (sagitalaPeEmisfera()) { sectiune(); privesteSectiunea(); } else aplica(); });
$('culori').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; st.nat = b.dataset.n === '1'; arbore(); aplica(); });
$('axe').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; const ax = b.dataset.a; if (ax && ax !== 'c' && ax !== st.sec.ax && !st.etSec) { st.et = null; st.etFibre = false; } st.sec.ax = ax; if (ax === 'c') { ['ms'].forEach(g => st.gr.delete(g)); ['mg', 'mw'].forEach(g => { st.gr.add(g); st.op[g] = 1; }); } arbore(); sagitalaPeEmisfera(); sectiune(); if (ax) privesteSectiunea(); });
$('poz').addEventListener('input', e => { const d = st.sec, f = e.target.value / 1000; d.v[d.ax] = d.ax === 'c' ? f : Math.round(LIM[d.ax][0] + f * (LIM[d.ax][1] - LIM[d.ax][0])); const p0 = d.p?.clone(); sectiune(); if (d.ax === 'c' && p0) { const q = d.p.clone().sub(p0); cam.position.add(q); ctl.target.add(q); } });
$('b-priveste').onclick = privesteSectiunea; $('b-intoarce').onclick = () => { const d = st.sec; d.inv[d.ax] = !d.inv[d.ax]; sectiune(); privesteSectiunea(); };
$('c-irm').onchange = e => { st.sec.irm = e.target.checked; aplica(); }; $('c-et').onchange = e => { st.sec.et = e.target.checked; sectiune(); arbore(); }; $('c-alb').onchange = e => { st.sec.alba = e.target.checked; if (st.sec.alba) st.sec.dif = st.sec.et = $('c-dif').checked = $('c-et').checked = true; sectiune(); arbore(); }; $('c-dif').onchange = e => { st.sec.dif = e.target.checked; if (st.sec.dif) st.sec.et = $('c-et').checked = true; sectiune(); arbore(); };
$('b-iso-x').onclick = () => { izoleaza(null); fisa(); };

/* „nervul optic” și „nucleii bazali” trebuie să găsească „Nerv optic” și „Nucleu…”: din fiecare cuvânt se încearcă și forma fără articol sau terminație. */
const TERM = ['ului', 'elor', 'ilor', 'ul', 'ele', 'ile', 'lor', 'lui', 'ii', 'ei', 'le', 'ua', 'a', 'e', 'i', 'u'], fara = w => { const t = TERM.find(t => w.endsWith(t) && w.length - t.length > 3); return t ? w.slice(0, -t.length) : w; }, LEG = /^(al|ale|a|ai|lui|si|de|din|cel|cea|the|of)$/;
/* Numerele se scriu în multe feluri: „ventriculul 4”, „ventriculul IV” și „ventriculul al patrulea” sunt același lucru, iar „lobulul V” nu este „lobulul VI”. */
const ROMANE = ['', 'i', 'ii', 'iii', 'iv', 'v', 'vi', 'vii', 'viii', 'ix', 'x', 'xi', 'xii'], ORDINE = {doilea: 2, treilea: 3, tertius: 3, tertii: 3, patrulea: 4, quartus: 4, quarti: 4, cincilea: 5, saselea: 6, saptelea: 7, optulea: 8, noualea: 9, zecelea: 10};
const numar = w => { if (ORDINE[w]) return String(ORDINE[w]); const m = /^(\d{1,2}|[ivx]+)([ab]?)$/.exec(w), n = m && (+m[1] || ROMANE.indexOf(m[1])); return n > 0 ? n + m[2] : ''; };
const numere = t => { const N = new Set(); t = norm(t); t.split(/[^a-z0-9]+/).map(numar).filter(Boolean).forEach(n => N.add(n).add(String(parseInt(n)))); if (/\bi[-–]iv\b/.test(t)) N.add('2').add('3'); return N; };
function cauta() {
  const q0 = norm($('q').value.trim()).split(/\s+/).filter(Boolean), qf = q0.filter(w => !LEG.test(w)), q = qf.length ? qf : q0, q1 = q.map(fara), qn = q.length > 1 ? q.map(numar) : [];
  const are = (t, N, exact) => q.every((w, i) => exact && qn[i] ? N.has(qn[i]) : t.includes(w) || t.includes(q1[i])), loc = s => (norm(s.ro).startsWith(q1[0]) ? 0 : 2) + (s.cheie.split(/[^a-z0-9]+/).some(c => c === q[0] || c === q1[0]) ? 0 : 1) + (q.every((w, i) => qn[i] || s.cheie.includes(w)) ? 0 : 1) + s.ro.length / 200;
  const gaseste = exact => [q.length ? LISTA.filter(s => are(s.cheie, s.numere ??= numere(s.ro + ' ' + s.la), exact)).map(s => [s, loc(s)]).sort((a, b) => a[1] - b[1]).slice(0, 60).map(x => x[0]) : [], q.length ? [...NOD.values()].filter(n => are(norm(n.nume), n.numere ??= numere(n.nume), exact)).slice(0, 6) : []];
  let [r, N] = gaseste(true); if (!r.length && !N.length && qn.some(Boolean)) [r, N] = gaseste(false); $('rez').hidden = !q.length;
  $('rez').replaceChildren(...N.map(n => el('li', {}, el('button', {type: 'button', onclick: () => { fisaNod(n); incadreaza(n.toate, null, 1.05); }}, n.nume, el('small', {textContent: 'Întreg, ' + nrS(n.toate.length)})))), ...(q.length && !r.length && !N.length ? [el('li', {className: 'nota', textContent: 'Nicio structură cu acest nume. Încearcă termenul latin sau doar o parte din cuvânt.'})] : r.map(s => el('li', {}, el('button', {type: 'button', onclick: () => selecteaza(s)}, numeComplet(s), el('small', {textContent: s.la}))))));
}
$('q').addEventListener('input', cauta); $('rez').addEventListener('click', () => { if (!mobil.matches) { $('q').value = ''; cauta(); } });
addEventListener('pointerdown', e => { if (!mobil.matches && !e.target.closest('#p-cauta')) $('rez').hidden = true; }); $('q').addEventListener('focus', cauta);

/* ---------- vederi ---------- */
const V3 = (x, y, z) => new THREE.Vector3(x, y, z);
const LIMBIC = /^(cingulum-pars|fornix$|columna-fornicis|commissura-fornicis|corpus-mammillare|stria-terminalis|nuclei-septales|tractus-mammillothalamicus|nucleus-anteroventralis)/, NERVI_TR = /^(tractus-opticus|(nervus-(opticus-ii|oculomotorius-iii|trochlearis-iv|trigeminus-v|abducens-vi|facialis-vii|vestibulocochlearis-viii|glossopharyngeus-ix|vagus-x|accessorius-xi|hypoglossus-xii)|radix-(sensoria|motoria)-nervi-trigemini)-[sd])/, WILLIS = /^arteria-(carotis-interna|cerebri-anterior-pars-prec|communicans|cerebri-media-pars-sph|cerebri-posterior|basilaris|vertebralis|superior-cer|inferior-(anterior|posterior)-cer)/;
const NUMITE = /^(fasciculus-(arcuatus|occipitofrontalis-inferior|longitudinalis-(inferior|superior-ii)|uncinatus)-s|tractus-(corticospinalis|frontalis-obliquus|frontopontinus)-s|radiatio-(optica|thalami-superior)-s|radiatio-corporis-callosi|pedunculus-cerebellaris-medius|cingulum-pars-frontoparietalis-s)$/; // fasciculele cu nume în vederea căilor
const ANCM = {'radices-anteriores-nervorum-spinalium-s': [8, 1499.5, -18.6], 'radices-posteriores-nervorum-spinalium-s': [9.4, 1484, -20.5], 'ganglia-spinalia-s': [15.4, 1504.3, -14.7], 'ligamentum-denticulatum-s': [9.5, 1492.8, -21.8]}; // unde se leagă numele structurilor care merg pe toată lungimea măduvei
const ANCP = {'nervus-medianus-s': [218, 1084, -13], 'nervus-ischiadicus-s': [64, 775, -61], 'nervus-femoralis-s': [61, 851, 42], 'nervus-radialis-d': [-216, 1217, -46], 'nervus-ulnaris-d': [-189, 1061, -38], 'nervi-intercostales-s': [28, 1313, 82], 'nervus-tibialis-s': [94, 305, -48], 'nervus-axillaris-d': [-137, 1368, -30], 'truncus-sympathicus-d': [-20, 1095, 7], 'nervus-saphenus-d': [-40, 402, -40], 'nervus-vagus-x-s': [31, 1355, -26], 'nervus-musculocutaneus-s': [209, 1231, -22], 'nervus-fibularis-profundus-d': [-98, 246, -30], 'nervus-obturatorius-d': [-48, 949, -21], 'cauda-equina': [0, 1017, -25], 'nervus-phrenicus-d': [-33, 1400, 15], 'nervus-cutaneus-femoris-lateralis-d': [-146, 818, 26], 'nervus-interosseus-posterior-antebrachii-s': [243, 985, -16]}; // un punct pe fiecare nerv lung, de unde pornește numele lui
const VEDERI = [
  ['Ansamblu deschis', 'Emisfera dreaptă, cu nucleii și ventriculii la vedere', {gr: [...CORTEX, 'bg', 'am', 'hp', 'th', 'di', 'hy', 've', 'bs', 'cbl', 'wm', 'nc', 'ms', 'pr'], emi: 'd', dir: V3(.86, .16, .5), pe: ['cxf', 'cxo', 'cxp', 'cbl', 'bs'], fara: s => s.g === 'wm' && s.s !== 'd'}],
  ['Suprafața encefalului', 'Girusuri, șanțuri, cerebel, trunchi', {gr: [...CORTEX, 'cbl', 'bs'], dir: V3(.92, .22, .34), pe: ['cxf', 'cxo', 'cxt', 'bs'], z: .8}],
  ['Substanța albă și cerebelul', 'Fără scoarță: coroana radiată, arborele vieții', {gr: ['wm', 'cbn', 'bs', 'cbl'], emi: 'sd', dir: V3(.9, .25, .4), pe: ['wm', 'bs'], z: .8, fara: s => s.g === 'cbl' && !/arbor-vitae/.test(s.id)}],
  ['Nucleii bazali', 'Cu talamusul, prin cortexul transparent', {gr: [...CORTEX, 'bg', 'th', 'di', 'hy', 'bn'], op: {cx: .08}, dir: V3(.6, .28, .75), pe: ['bg', 'th', 'bn'], fara: s => s.g === 'bn' && (s.in === 'punte' || s.in === 'bulb')}],
  ['Sistemul limbic', 'Hipocampul, fornixul, corpii mamilari, nucleul anterior al talamusului, cingulum și amigdala', {gr: [...CORTEX, 'hp', 'am', 'th', 'di', 'hy', 'wa', 'wm', 'bg', 'wc', 'bs'], op: {cx: .07}, dir: V3(.86, .24, .45), iso: s => LIMBIC.test(s.id) || s.id === 'hippocampus-' + s.s || s.id === 'corpus-amygdaloideum-' + s.s, pe: [], z: 1, mici: true, repere: ['cingulum-pars-frontoparietalis-s'], anc: {'cingulum-pars-frontoparietalis-s': [9.4, 1658.2, 9]}, et: s => LIMBIC.test(s.id) || s.id === 'fornix-totus' || /^(hippocampus|corpus-amygdaloideum)/.test(s.id),
    cv: [[/^(fornix|columna-fornicis|commissura-fornicis)/, '#ead7ad'], [/^cingulum/, '#cf9d8a'], [/^stria-terminalis/, '#d8b98a'], [/^tractus-mammillo/, '#d9c08c'], [/^hippocampus/, '#c98d62'], [/^corpus-amygd/, '#b05c62'], [/^corpus-mammillare/, '#a0607e'], [/^nucleus-anteroventralis/, '#7f9ea6'], [/^nuclei-septales/, '#b98a70']]}],
  ['Talamusul', 'Nucleii din stânga, colorați pe grupuri', {gr: ['th'], det: ['th'], sec: ['x', 3], et0: false, cul: {}, dir: V3(.42, .9, -.1), pe: s => s.id === 'thalamus-s', z: 1, et: s => s.g === 'th', fara: s => s.g === 'th' && (s.s !== 's' || /^nucleus-reticularis/.test(s.id))}],
  ['Hipotalamusul', 'Jumătatea dreaptă, văzută din linia mediană, așezată în secțiunea reală', {gr: ['hy', 'di', 'wa'], det: ['hy', 'hipofiza'], sec: ['x', 0], inv: true, fer: true, et0: false, ops: {'nucleus-periventricularis-hypothalami-d': .22, 'nucleus-periventricularis-dorsalis-hypothalami-d': .5}, dir: V3(.985, .06, .16), pe: s => /^(hypothalamus-d|adenohypophysis)$/.test(s.id), z: 1, et: s => s.g === 'hy' && !/^hypothalamus/.test(s.id) || /^(neurohypophysis|adenohypophysis|chiasma-opticum|columna-fornicis-d|tractus-mammillothalamicus-d)$/.test(s.id), repere: ['commissura-anterior'], anc: {'commissura-anterior': [0, 1625.4, 10.5]}, fara: s => s.g === 'hy' && (s.s !== 'd' || /^hypothalamus/.test(s.id)) || s.g === 'di' && !/hypophysis|chiasma/.test(s.id) || s.g === 'wa' && !/^(columna-fornicis|tractus-mammillothalamicus)-d$/.test(s.id)}],
  ['Hipocampul', 'Segmentele din stânga: cornul lui Ammon, girusul dințat, subiculul', {gr: ['hp'], det: ['hp'], sec: ['x', 3], et0: false, cul: {}, dir: V3(.6, .75, .3), pe: s => s.id === 'hippocampus-s', z: 1.05, et: s => s.g === 'hp', fara: s => s.g === 'hp' && s.s !== 's'}],
  ['Hipocampul în secțiune', 'Segmentele pe imaginea IRM, într-un plan coronal', {gr: [...CORTEX, 'hp', 'am', 'th', 'di', 'hy', 'bg', 've', 'bs', 'bn', 'cbl', 'cbn'], det: ['hp'], sec: ['y', -25], etSec: true, dir: V3(0, .02, 1), pe: s => s.id === 'hippocampus-s', z: 1.5, et: s => s.s === 's' && (s.g === 'hp' || s.id === 'gyrus-parahippocampalis-s')}],
  ['Amigdala', 'Nucleii din stânga, colorați pe grupuri', {gr: ['am'], det: ['am'], sec: ['x', 3], et0: false, cul: {}, dir: V3(.6, .45, .75), pe: s => s.id === 'corpus-amygdaloideum-s', z: 1.15, et: s => s.g === 'am', fara: s => s.g === 'am' && s.s !== 's'}],
  ['Căile substanței albe', 'Proiecție, asociație, comisuri', {gr: ['wp', 'wa', 'wc', 'wk', 'bs'], op: {bs: .25}, dir: V3(.8, .25, .55), pe: ['wp', 'wa', 'wc'], etFibre: 1, et: s => NUMITE.test(s.id)}],
  ['Structurile substanței albe', 'Masa albă din stânga, desfăcută: capsule, coroana radiată, corp calos, fascicule', {gr: ['wm', 'bs'], det: ['wm'], op: {bs: .5}, ops: {'fasciculus-longitudinalis-superior-et-arcuatus-massa-alba-s': .3, 'capsula-extrema-massa-alba-s': .3, 'capsula-externa-massa-alba-s': .3}, dir: V3(.86, .34, .42), pe: s => s.id === 'substantia-alba-hemispherii-cerebri-s', z: .95, et: s => inMasa(s) && s.s === 's', fara: s => s.g === 'wm' && (s.s === 's' ? LOBARA.test(s.id) : inMasa(s) || s.id.startsWith('corpus-medullare'))}],
  ['Corpul calos și fornixul', 'Masa albă din stânga, văzută dinspre linia mediană', {gr: ['wm', 'wa', 'wc', 'bs'], det: ['wm'], op: {bs: .35}, dir: V3(-.9, .3, .3), pe: s => s.id === 'substantia-alba-hemispherii-cerebri-s', z: .95, et: s => inMasa(s) || /^(fornix|commissura-anterior)$/.test(s.id), fara: s => s.g === 'wm' ? inMasa(s) ? s.s !== 's' || LOBARA.test(s.id) : s.s !== 's' : /^w/.test(s.g) && !/^(fornix|commissura-anterior)$/.test(s.id)}],
  ['Lobulii cerebelului', 'De la I la X, fiecare o bandă continuă peste vermis', {gr: ['cbl', 'bs'], det: ['cerebel'], dir: V3(.12, -.4, -.9), pe: ['cbl'], z: .85, mici: true, et: s => /^lobulus-(vi|viiia|viiib|ix)-cerebelli-v|^lobulus-(viia-crus-i|viia-crus-ii|viib)-cerebelli-s|^lobulus-v-cerebelli-d/.test(s.id)}],
  ['Ventriculii', 'Cavitățile și plexul coroid', {gr: [...CORTEX, 've', 'bs', 'cbl'], op: {cx: .05, bs: .1, cbl: .05, ve: .92}, ops: {'ventriculus-lateralis-s': .55, 'ventriculus-lateralis-d': .55}, dir: V3(.75, .3, .6), pe: ['ve'], sari: 'canalis-centralis', f: 1.1}],
  ['Nucleii nervilor cranieni', 'Din spate, prin trunchiul transparent: motor cu roșu, senzorial cu albastru, parasimpatic cu ocru', {gr: ['bs', 'cn'], det: RELIEF, op: {bs: .17}, dir: V3(.34, .16, -.93), pe: s => s.g === 'cn' && !/accessorii/.test(s.id), z: .92, mici: true, et: s => s.g === 'cn'}],
  ['Nucleii trunchiului cerebral', 'Substanța neagră, nucleul roșu, oliva, rafeul, coliculii și formația reticulară', {gr: ['bs', 'bn'], det: RELIEF, op: {bs: .15}, ops: {'nuclei-pontis-s': .16, 'nuclei-pontis-d': .16, 'formatio-reticularis-mesencephali-s': .2, 'formatio-reticularis-pontis-pars-oralis-s': .2, 'formatio-reticularis-pontis-pars-caudalis-s': .2, 'formatio-reticularis-medullae-oblongatae-s': .2}, dir: V3(.86, .2, .46), pe: s => s.g === 'bn', z: .95, mici: true, et: s => s.g === 'bn'}],
  ['Nervii cranieni', 'De la II la XII, la ieșirea din trunchi', {gr: ['bs', 'nc', 'di'], det: RELIEF.map(k => k + '-relief'), dir: V3(.6, -.12, .8), pe: ['bs'], z: .9, zm: 1.08, mici: true, scurt: 15, et: s => s.g === 'nc', fara: s => s.g === 'nc' && !NERVI_TR.test(s.id) || s.g === 'di' && s.id !== 'chiasma-opticum'}],
  ['Relieful trunchiului, din față', 'Piramide, olive, pedunculii cerebrali, șanțul bazilar', {gr: ['bs'], det: RELIEF.map(k => k + '-relief'), dir: V3(.28, .02, .96), pe: ['bs'], z: 1.05, mici: true, et: s => /^(basis-ped|fossa-inter|sulcus-bas|pons$|pyramis.*-s|oliva-s|decussatio|tuberculum-trig.*-s)/.test(s.id) && !/basis.*-d$/.test(s.id)}],
  ['Relieful trunchiului, din spate', 'Coliculii și podeaua ventriculului IV: colicul facial, trigonuri, strii', {gr: ['bs'], det: RELIEF.map(k => k + '-relief'), dir: V3(.18, .3, -.94), pe: ['bs'], z: 1.05, mici: true, et: s => /^(lamina|striae|(eminentia|area-(vest|post)|colliculus-fac|trigonum-nervi-hyp|tuberculum-cun).*-s|(trigonum-nervi-vagi|tuberculum-gra|tuberculum-trig).*-d)/.test(s.id) && s.g === 'bs'}],
  ['Măduva și rădăcinile', 'Fisura anterioară, radicelele, ganglionii și ligamentele dințate, în zona cervicală', {gr: ['ms', 'pr', 'me'], dir: V3(.5, .12, .86), pe: s => /cervicale-c[567]$/.test(s.id), z: 1.7, et: s => !!ANCM[s.id] || /cervicale-c6$/.test(s.id), fara: s => s.g === 'me' && !/^ligamentum-dent/.test(s.id), anc: ANCM}],
  ['Arterele creierului', 'Poligonul Willis, văzut de jos: carotidele interne și sistemul vertebrobazilar', {gr: ['ar', ...CORTEX, 'bs', 'cbl', 'nc', 'di'], op: {cx: .13, cbl: .16, bs: 1}, dir: V3(.1, -.9, .42), pe: s => /^(arteria-(cerebri-anterior-pars-prec|communicans|cerebri-media-pars-sph|basilaris))/.test(s.id), z: .8, mici: true, et: s => WILLIS.test(s.id), fara: s => /^(arcus-aortae|truncus-brachio|arteria-(carotis-(communis|externa)|subclavia|meningea|spinalis))/.test(s.id) || /^(nc|di)$/.test(s.g) && !/^(chiasma-opticum|nervus-opticus|tractus-opticus|nervus-oculomotorius)/.test(s.id)}],
  ['Dura mater și sinusurile', 'Coasa, cortul, drenajul venos', {gr: ['me', 'vn', 'bs', 'sk'], op: {sk: .1, me: .85}, dir: V3(.8, .4, -.45), pe: ['sk']}],
  ['Măduva în secțiune', 'Căi senzoriale și motorii la C7', {gr: ['mg', 'mw'], sec: ['c', .19]}],
  ['Secțiune coronală cu IRM', 'Structuri numite pe imagine', {gr: [...CORTEX, 'bg', 'am', 'hp', 'th', 'di', 'hy', 've', 'bs', 'bn', 'cbl', 'cbn'], sec: ['y', -18]}],
  ['Sistemul nervos periferic', 'Plexuri și nervi, pe schelet', {gr: ['nc', 'pr', 'pc', 'pb', 'pi', 'pl', 'ps', 'sy', 'ms', 'sk', 'sv', 'so', 'bs', 'cbl', ...CORTEX], op: {sk: .14, sv: .22, so: .22}, dir: V3(.25, .04, .97), pe: ['so', 'sk'], et: () => false, repere: Object.keys(ANCP), anc: ANCP}],
  ['Ochiul și mușchii lui', 'Cei șase mușchi care mișcă ochiul, ridicătorul pleoapei și nervii III, IV, VI', {gr: ['ey', 'nc'], dir: V3(.86, .3, .42), pe: s => s.g === 'ey' && s.s === 's', z: 1.15, et: s => s.s === 's' && (/^musculus|^sclera/.test(s.id) || /^nervus-(opticus|oculomotorius|trochlearis|abducens)/.test(s.id)), fara: s => s.s === 'd' || /^glandula-lac/.test(s.id) || s.g === 'nc' && !/^nervus-(opticus|oculomotorius|trochlearis|abducens)/.test(s.id)}],
  ['Coloana vertebrală', 'Vertebre, discuri și rădăcinile care ies prin găurile intervertebrale', {gr: ['sv', 'ms', 'pr'], dir: V3(.82, .12, .5), pe: s => /-l[1-5]$/.test(s.id) && s.g === 'sv', z: 1.1, et: s => s.g === 'sv' && /-(l[1-5]|l5-s1|l4-l5|l3-l4)$|^os-sacrum/.test(s.id)}],
];
function vederi() { $('vederi').replaceChildren(...VEDERI.map(([n, d], i) => el('button', {type: 'button', title: d, ariaPressed: String(st.baza === i), onclick: () => vedere(i)}, el('b', {textContent: n}), el('small', {textContent: d})))); $('vederi').children[st.baza]?.scrollIntoView({block: 'nearest', inline: 'nearest'}); }
function vedere(i, faraPanou) {
  const v = VEDERI[i][2]; st.vedere = i; st.gr = new Set(v.gr); st.op = {}; st.ops = new Map(Object.entries(v.ops || {})); st.opT = null; st.anc = v.anc || null; st.baza = i; st.det = new Set(v.det || []); st.nod = null; st.scoase.clear(); st.pasi = []; bara(); st.et = v.et || null; st.etSec = !!v.etSec; st.etFibre = !!v.etFibre; st.cul = v.cul || null; st.cv = v.cv || null; st.mici = !!v.mici; st.scurt = v.scurt || 0; st.ascunse.clear(); LISTA.forEach(s => s.asc && st.ascunse.add(s.id)); if (v.fara) LISTA.forEach(s => v.fara(s) && st.ascunse.add(s.id)); if (!v.gr.includes('mg')) st.ascunse.add('canalis-centralis'); st.emi = v.emi || 'sd'; st.sel = null; st.iso = null; $('iso-bara').hidden = true; fisa();
  for (const [k, o] of Object.entries(v.op || {})) (k === 'cx' ? CORTEX : [k]).forEach(g => st.op[g] = o);
  st.sec.ax = ''; st.fer = null; st.repere = v.repere || null; if (v.sec) { st.sec.ax = v.sec[0]; st.sec.v[v.sec[0]] = v.sec[1]; st.sec.inv[v.sec[0]] = !!v.inv; st.fer = v.fer ? v.sec[1] : null; st.sec.irm = true; $('c-irm').checked = true; } st.sec.et = v.et0 ?? true; $('c-et').checked = st.sec.et; if (v.iso) izoleaza(new Set(LISTA.filter(v.iso).map(s => s.id)), 'sistemul limbic');
  if (mobil.matches && !faraPanou) panou(null); vederi(); arbore(); sectiune();
  if (v.sec && !v.dir) privesteSectiunea(); else incadreaza(LISTA.filter(s => (v.iso ? st.iso.has(s.id) : v.pe.call ? v.pe(s) : v.pe.includes(s.g)) && s.id !== v.sari), v.dir, mobil.matches && v.zm || v.z || 1);
}

/* ---------- surse ---------- */
function surse() {
  const a = (t, u) => `<a href="${u}" target="_blank" rel="noopener">${t}</a>`;
  $('surse-c').innerHTML = `<h2 id="surse-h">Surse și limite</h2>
<p>Toate formele vin din baze de date deschise, aduse în același spațiu. Este un instrument de studiu, nu unul de diagnostic.</p>
<h3>De unde vin structurile</h3><ul>
<li>Nervi, vase, schelet, meninge: ${a('Z-Anatomy', 'https://github.com/LluisV/Z-Anatomy')} (CC BY-SA 4.0), derivat din ${a('BodyParts3D', 'https://dbarchive.biosciencedbc.jp/en/bodyparts3d/desc.html')}, The Database Center for Life Science (CC BY-SA 2.1 JP). Conține și modele de la University of Dundee: nervi cranieni (CC BY 4.0), ureche internă (CC BY-NC-SA 4.0).</li>
<li>Cortex, cerebel, substanță albă, trunchi, ventriculi, nuclei bazali mari și imaginea din secțiuni: un creier uman real, scanat ex vivo la 7 Tesla cu 100 µm, ${a('Edlow și colab. 2019', 'https://doi.org/10.1038/s41597-019-0254-8')}, ${a('OpenNeuro ds002179', 'https://openneuro.org/datasets/ds002179')} (CC0).</li>
<li>Numele girusurilor și șanțurilor: parcelarea Destrieux 2010, transferată automat de la 40 de persoane din seturile OpenNeuro ds000001, ds000009 și ds000114.</li>
<li>Nucleii hipotalamusului: ${a('Neudorfer și colab. 2020', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC7492465')}, ${a('atlasul de pe Zenodo', 'https://zenodo.org/records/3942115')} (CC BY 4.0).</li>
<li>Regiunile hipotalamusului, zona incerta, nucleul ventral posteromedial, tractul mamilotalamic, oliva: ${a('Allen Human Reference Atlas 3D', 'https://community.brain-map.org/t/allen-human-reference-atlas-3d-2020-new/405')}, după ${a('Ding și colab. 2016', 'https://doi.org/10.1002/cne.24080')}.</li>
<li>Nuclei subcorticali: ${a('MASSP 2.0', 'https://doi.org/10.7554/eLife.59430')}, Bazin și colab. (CC BY 4.0).</li>
<li>Nuclei talamici, hipocamp, amigdală: segmentare FreeSurfer 7.4.1 a șablonului ICBM 2009c, distribuită prin ${a('TemplateFlow', 'https://www.templateflow.org')}.</li>
<li>Numele lobulilor cerebelului: ${a('SUIT', 'https://doi.org/10.1016/j.neuroimage.2006.05.056')}, Diedrichsen și colab. (CC BY-NC 3.0).</li>
<li>Căi: ${a('atlasul HCP1065', 'https://doi.org/10.1038/s41467-022-32595-4')}, Yeh 2022 (CC BY-SA 4.0), din datele Human Connectome Project.</li>
<li>Măduvă: ${a('PAM50', 'https://pubmed.ncbi.nlm.nih.gov/29061527/')}, De Leener și colab. 2018. Secțiunea transversală folosește contururile lui la 158 de niveluri. Aria umflăturii lombare: ${a('Joo și colab. 2025', 'https://ir.ymlib.yonsei.ac.kr/handle/22282913/204654')} și ${a('Frostell și colab. 2016', 'https://doi.org/10.3389/fneur.2016.00238')}.</li>
<li>Grosimea nervilor, măsurată la ecografie: ${a('Grusauskiene și colab. 2024', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC11241269')}, ${a('Bae și An 2021', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC8104199')} și ${a('2022', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9239665')}; sciaticul în șanțul fesier: ${a('Chen și colab. 2018', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6029205')}; rădăcinile cervicale și trunchiurile plexului brahial: ${a('Won și colab. 2012', 'https://read.qxmd.com/read/23055312/measurement-of-cross-sectional-area-of-cervical-roots-and-brachial-plexus-trunks')}; axilarul: ${a('Yoon și colab. 2019', 'https://doi.org/10.1002/mus.26480')}; frenicul: ${a('Bedewi și colab. 2023', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10378953')}. Facialul și cohlearul, la RMN: ${a('Özdemir și Kavak 2019', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC7387841')}; obturatorul, la disecție: ${a('Prabhu și colab. 2025', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12134726')}; rădăcinile sciaticului, la RMN: ${a('Chaves și colab. 2018', 'https://pubmed.ncbi.nlm.nih.gov/29575220/')}.</li>
<li>Lărgimea sacului dural: la gât, ${a('Kato și colab. 2012', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3535246')} (1.211 persoane); lombar, ${a('Iwahashi și colab. 2016', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4972364')}. Radicelele C1: ${a('Tubbs și colab. 2007', 'https://pubmed.ncbi.nlm.nih.gov/17330847')}.</li>
<li>Diametrul arterelor: carotida internă, ${a('Baz și colab. 2021', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC8398484')}; bazilara, ${a('Rai și colab. 2013', 'https://jnis.bmj.com/content/5/6/597')}; vertebrala în craniu și începutul cerebralelor mijlocie și posterioară, ${a('Victorino și colab. 2025', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12372574')}; vertebrala la gât, ${a('Spasojević și colab. 2020', 'https://journals.viamedica.pl/folia_morphologica/article/view/64377')}.</li>
<li>Stelele din fundal: poziții și culori reale din jurul centrului galactic, catalogul XHIP / Hipparcos, prin ${a('d3-celestial', 'https://github.com/ofrohn/d3-celestial')}. Galaxia este un desen stilizat, iar muzica este compusă pentru acest atlas.</li>
<li>Șablonul comun în care sunt aduse toate: ICBM 152 2009c, © 1993-2004 Louis Collins, McConnell Brain Imaging Centre, McGill University.</li></ul>
<h3>Cât de sigur este fiecare lucru</h3><ul>${Object.values(PRECIZIE).map(p => `<li>${p[1]}</li>`).join('')}</ul>
<h3>Ce lipsește sau este simplificat</h3><ul>
<li>Plexul cervical, nervul frenic, nervii laringei recurenți, arterele spinale longitudinale și fasciculele lateral și medial ale plexului brahial nu există în sursă: sunt desenate după reperele vecine, deci traseul lor este orientativ. Ramurile posterioare ale nervilor spinali și nervul gluteal inferior lipsesc.</li>
<li>În cornul temporal, lichidul se vede pe scanare ca o fantă foarte subțire, mai ales în dreapta. Forma ventriculului și a plexului coroid este acolo orientativă.</li>
<li>Nucleii hipotalamusului vin din media a 990 de persoane și sunt potriviți la peretele ventriculului III. Forma lor este netezită, iar între ei este lăsat puțin spațiu ca să se distingă; țesutul transparent din jur este cel din creierul scanat. La RMN limitele dintre ei nu se văd toate direct, deci unele sunt deduse din repere. Aria preoptică laterală și eminența mediană nu sunt separate.</li>
<li>Nucleii nervilor cranieni au poziție orientativă și formă simplificată. Nucleii senzitivi ai trigemenului apar ca o singură coloană.</li>
<li>Nervii și vasele sunt redesenate ca tuburi continue, după linia mediană din Z-Anatomy. Pentru nervii mari ai membrelor, plexul brahial, frenic, facial, cohlear, carotida internă, bazilară, vertebrală și începutul arterelor cerebrale mijlocie și posterioară, grosimea este media publicată; la ramurile fără cifră publicată este orientativă. Radicelele spinale, coada de cal, sacul dural cu tecile rădăcinilor, ligamentul dințat, comunicanta anterioară și porțiunile de lângă trunchi ale nervilor III, IV, V și VI au fost refăcute după descrierea clasică, deci traseul lor exact este orientativ.</li>
<li>Structurile din masa de substanță albă (corp calos, capsule, coroana radiată, fascicule) nu au granițe vizibile la IRM. Limitele lor sunt calculate din densitatea fibrelor HCP1065 și din nucleii vecini ai aceluiași creier, deci sunt orientative. Fasciculele se întretaie în realitate, iar aici fiecare punct aparține celui dominant.</li>
<li>Culorile naturale imită țesutul proaspăt și sunt alese, nu măsurate. Și culorile fibrelor sunt alese: galben-portocaliu pentru comisuri, albastru-violet pentru proiecție, verde pentru asociație, roz pentru sistemul limbic, roșu-cărămiziu pentru cerebel. Butonul cu paletă arată fiecare structură în culoarea ei.</li>
<li>Arahnoida, pia mater și cisternele nu sunt modelate.</li>
<li>Radiația acustică și bucla Meyer lipsesc din atlasul de fascicule. Aici sunt calculate prin substanța albă a creierului scanat, între capetele lor cunoscute.</li>
<li>În vermis, fisurile dintre lobuli sunt citite pe creierul scanat, pe planurile sagitale din apropierea liniei mediane. În emisferele cerebeloase, limitele vin din atlasul SUIT, iar în adâncime pot fi decalate cu câțiva milimetri. Unde un lobul trece dintr-o emisferă în vermis prin fundul unui șanț, legătura lui a fost desenată la suprafață ca o fâșie îngustă, deci lățimea ei acolo este orientativă.</li>
<li>Foliile cerebelului sunt reconstruite din lamele de substanță albă văzute la IRM și netezite de-a lungul lor. Șanțurile foarte fine dintre folii nu se văd toate.</li>
<li>Scoarța și cerebelul aparțin unei singure persoane, deci forma șanțurilor diferă de la om la om. Limitele dintre arii sunt trasate automat și pot greși cu câțiva milimetri, mai ales la șanțurile mici.</li>
<li>Partea de jos a bulbului a fost îndoită în piesa scanată și este completată după alt atlas. Subcâmpurile hipocampului și nucleii talamici vin dintr-un creier mediu și nu urmează perfect imaginea.</li>
<li>În secțiunea prin măduvă, împărțirea tracturilor pe segmente (S, L, T, C), tractul spinocerebelos posterior, tractul Lissauer și cornul lateral sunt desenate schematic, după descrierea clasică. La om, ordinea pe segmente din tractul corticospinal lateral este discutată. Sub S1 forma este dedusă din ultimul nivel complet al șablonului. Umflătura lombară era prea subțire în șablon (cel mult 40 mm²) și a fost adusă la aria măsurată la RMN, până la 59 mm².</li>
<li>Volumele structurilor din encefal sunt măsurate în spațiul MNI, care este mai mare decât un creier obișnuit; cele ale măduvei sunt în milimetrii corpului.</li>
<li>Corpul este al unui singur bărbat adult. Craniul, dura mater, sinusurile, arterele și nervii lui au fost deplasate și îndoite local, ca să se așeze pe creierul scanat, care este al altei persoane. Pe alocuri rămân atingeri de 2-4 mm, de pildă între osul sfenoid și polul temporal stâng.</li></ul>
<p>Afișare: ${Math.round(R.domElement.width)} × ${Math.round(R.domElement.height)} pixeli, secțiunea ${!felie ? 'nu a fost deschisă încă' : simplu ? 'compusă de procesor (' + simplu.replace(/[<&]/g, ' ') + ')' : 'desenată de placa video'}.</p>
<form method="dialog"><button>Închide</button></form>`; $('surse').showModal();
}
$('b-surse').onclick = surse; $('surse').addEventListener('click', e => { if (e.target === $('surse')) $('surse').close(); });
addEventListener('keydown', e => { if (e.key === 'Escape' && !$('surse').open) { if (st.sel || st.nod) selecteaza(null); else if (st.iso) izoleaza(null); } if (e.key === '/' && document.activeElement !== $('q')) { e.preventDefault(); panou('cauta'); $('q').focus(); } });
addEventListener('resize', () => { cheieE = ''; alegeEtichete(); dimensiune(); }); new ResizeObserver(dimensiune).observe(cv);
/* Numărul real de pixeli ai pânzei, când browserul raportează o densitate prea mică. */
try { new ResizeObserver(([e]) => { const q = Math.min(2, e.devicePixelContentBoxSize[0].inlineSize / e.contentRect.width); if (q > CLAR + .05) { CLAR = clarM = q; claritate(q); redeseneaza(); } }).observe(cv, {box: 'device-pixel-content-box'}); } catch (e) {}
 new ResizeObserver(() => document.documentElement.style.setProperty('--sec-h', $('p-sectiune').offsetHeight + 'px')).observe($('p-sectiune')); cv.addEventListener('webglcontextrestored', () => aplica());
const dinHash = () => { const s = S.get(decodeURIComponent(location.hash.slice(1))); if (s && s !== st.sel) selecteaza(s); return s; };
addEventListener('hashchange', dinHash);

/* ---------- pornire ---------- */
try {
  const j = await (await fetch('data/atlas.json' + VER)).json(); META = j.meta; LISTA = j.structuri;
  const t = META.T; Tm = new THREE.Matrix4().set(...t.slice(0, 4), ...t.slice(4, 8), ...t.slice(8, 12), 0, 0, 0, 1); Ti = Tm.clone().invert();
  LISTA.forEach((s, i) => { s.nr = i + 1; S.set(s.id, s); s.cheie = norm(s.ro + ' ' + s.la + ' ' + (LAT[s.s] || '') + ' ' + s.id); (FIS[s.g] ??= new Set()).add(s.f); if (s.g === 'ms') SEG.push({nume: s.la.split(' ').pop(), sus: s.b[1] + s.b[4], jos: s.b[1], mij: s.b[1] + s.b[4] / 2}); }); SEG.sort((a, b) => b.mij - a.mij); organizeaza();
  dimensiune(); cam.position.set(400, 1700, 500); ctl.target.set(0, 1620, -20); panou(mobil.matches ? null : 'vederi'); vedere(0, true); zbor && (zbor.t = -1e4); requestAnimationFrame(cadru); dinHash();
  /* legătura pentru celelalte părți ale atlasului (histologie, fiziologie, farmacologie, patologie) */
  window.NeuroAtlas = {structuri: LISTA, dupaId: id => S.get(id), selecteaza: id => selecteaza(S.get(id) || null), izoleaza: (ids, nume) => izoleaza(ids ? new Set(ids) : null, nume || ''), vedere, intreguri: NOD, lant, arata: ids => { arata(ids.map(i => S.get(i))); dupaSchimbare(); }, ascunde: ids => ascunde(ids.map(i => S.get(i))), readuTot: () => readu(true), fisaIntreg: id => fisaNod(NOD.get(id)), stare: st, _: {R, scena, cam, ctl, sub, aduce, gata: () => !Object.keys(TAIAT).some(k => TAI[k] && !TAI[k].m) && !inLucru.size && !zbor}};
} catch (e) { console.error(e); $('incarca').hidden = false; $('incarca-t').textContent = 'Atlasul nu s-a încărcat. Reîncarcă pagina. Dacă ai deschis fișierul direct de pe disc, folosește adresa site-ului.'; }
