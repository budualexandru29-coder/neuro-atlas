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
}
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
  N: 'Z-Anatomy / BodyParts3D', V: 'Z-Anatomy / BodyParts3D', K: 'Z-Anatomy / BodyParts3D', G: 'Z-Anatomy / BodyParts3D', R: 'Z-Anatomy / BodyParts3D',
};
const PRECIZIE = {
  S: ['#74e6d3', 'Segmentată din date IRM.'],
  T: ['#8fc7ff', 'Reconstruită prin tractografie. Arată traiectul probabil al fibrelor, nu axoni individuali.'],
  M: ['#f1cf6b', 'Model anatomic al unui singur corp de referință. Traiectul individual poate varia.'],
  A: ['#ffa36b', 'Aproximată: în sursă are sub 20 mm³, deci forma ei nu este sigură.'],
  P: ['#ff8a80', 'Poziție schematică: locul este orientativ, iar forma este simplificată.'],
};
const LAT = {s: 'stânga', d: 'dreapta', v: 'vermis', '': ''};

/* ---------- scena ---------- */
const cv = $('scena');
let R;
try { R = new THREE.WebGLRenderer({canvas: cv, antialias: true, stencil: true, powerPreference: 'high-performance'}); }
catch (e) { $('incarca-t').textContent = 'Browserul nu a putut porni WebGL 2. Încearcă un browser actualizat, cu accelerarea grafică pornită.'; throw e; }
const mobil = matchMedia('(max-width:820px),(max-height:480px)');
const calm = matchMedia('(prefers-reduced-motion:reduce)');
const CLAR = Math.min(devicePixelRatio || 1, 2); let clar = CLAR, clarM = CLAR; R.setPixelRatio(CLAR);
function claritate(q) { if (q !== clar) { clar = q; R.setPixelRatio(q); } }
R.localClippingEnabled = true;
const scena = new THREE.Scene(); scena.background = new THREE.Color('#05070d');
const cam = new THREE.PerspectiveCamera(32, 1, 1, 12000);
scena.add(new THREE.HemisphereLight('#fff1ea', '#2b2333', .82));
const contra = new THREE.DirectionalLight('#8fb4ff', .55); contra.position.set(.9, -.25, .35); cam.add(contra, contra.target); contra.target.position.set(0, 0, -1);
const lum = new THREE.DirectionalLight('#fffaf4', 2.75); lum.position.set(-.5, .8, 1); cam.add(lum, lum.target); lum.target.position.set(0, 0, -1); scena.add(cam);
const ctl = new OrbitControls(cam, cv); ctl.enableDamping = !calm.matches; ctl.dampingFactor = .12; ctl.minDistance = 8; ctl.maxDistance = 6000; ctl.zoomToCursor = true;
const radacina = new THREE.Group(); scena.add(radacina);
let murdar = true; const redeseneaza = () => { murdar = true; };
ctl.addEventListener('change', redeseneaza);

/* ---------- date ---------- */
const S = new Map(); let LISTA = [], META, Tm, Ti;
const plan = new THREE.Plane(new THREE.Vector3(1, 0, 0), 0);
const st = {gr: new Set(), op: {}, ops: new Map(), ascunse: new Set(), scoase: new Set(), pasi: [], nod: null, baza: 1, nume: true, limite: true, et: null, emi: 'sd', iso: null, sel: null, sec: {ax: '', v: {x: -3, y: -18, z: 4, c: .22}, inv: {x: false, y: false, z: false, c: false}, irm: true, et: true, doar: false}, vedere: null, nat: true};

async function octeti(cale, pas) {
  const r = await fetch(cale); if (!r.ok) throw new Error(cale + ': ' + r.status);
  let b;
  if (r.body && pas) { const c = []; let n = 0; const rd = r.body.getReader(); for (;;) { const {done, value} = await rd.read(); if (done) break; c.push(value); n += value.length; pas(n); } b = new Uint8Array(n); let o = 0; for (const x of c) { b.set(x, o); o += x.length; } }
  else b = new Uint8Array(await r.arrayBuffer());
  if (b[0] === 0x1f && b[1] === 0x8b) b = new Uint8Array(await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());
  return b;
}
const inLucru = new Map(); let total = 0, primit = 0;
function progres() { const n = inLucru.size; $('incarca').hidden = !n; $('incarca-b').style.width = (total ? Math.min(100, primit / total * 100) : 0) + '%'; $('incarca-t').textContent = n ? 'Se încarcă ' + [...inLucru.values()].join(', ') + '…' : ''; if (!n) total = primit = 0; }
const NUMEF = {cortex: 'cortexul', nuclei: 'nucleii', cai: 'căile', alba: 'substanța albă', trunchi: 'trunchiul', cerebel: 'cerebelul', ventriculi: 'ventriculii', meninge: 'meningele', 'nervi-cranieni': 'nervii cranieni', maduva: 'măduva', 'nervi-spinali': 'nervii spinali', vase: 'vasele', simt: 'organele de simț', schelet: 'scheletul', corp: 'suprafața corpului', irm: 'imaginea IRM'};
const fisiere = new Map();
function aduce(f) {
  if (!fisiere.has(f)) {
    total += META.marime[f] || 0; inLucru.set(f, NUMEF[f] || f); progres(); let ult = 0;
    fisiere.set(f, octeti(`data/${f}.bin`, n => { primit += n - ult; ult = n; progres(); }).then(b => { for (const s of LISTA) if (s.f === f) construieste(s, b); })
      .catch(e => { fisiere.delete(f); console.error(e); $('eticheta').hidden = true; anunta('Nu am putut încărca ' + (NUMEF[f] || f) + '. Verifică internetul și încearcă din nou.'); })
      .finally(() => { inLucru.delete(f); progres(); aplica(); }));
  }
  return fisiere.get(f);
}
function anunta(t) { $('incarca').hidden = false; $('incarca-t').textContent = t; setTimeout(progres, 5000); }

/* Formatul fișierelor .bin este descris în README. */
function construieste(s, B) {
  let o = s.o; const n = s.nv, [bx, by, bz, ex, ey, ez] = s.b, lo = [bx, by, bz], e = [ex, ey, ez];
  const u16 = k => { const a = new Uint16Array(k); for (let i = 0; i < k; i++) a[i] = B[o + i] | B[o + k + i] << 8; o += 2 * k; return a; };
  const zz = v => (v >>> 1) ^ -(v & 1);
  const pos = new Float32Array(n * 3), g = new THREE.BufferGeometry();
  const lin = s.ln ? u16(s.ln) : null;
  for (let c = 0; c < 3; c++) { const a = u16(n); let x = 0; for (let i = 0; i < n; i++) { x = (x + zz(a[i])) & 65535; pos[i * 3 + c] = lo[c] + x / 65535 * e[c]; } }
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
    if (s.ao) { const q = new Uint8Array(n); let x = 0; for (let i = 0; i < n; i++) q[i] = x = (x + B[o++]) & 255; g.setAttribute('ao', new THREE.BufferAttribute(q, 1, true)); if (s.li) { const l = new Uint8Array(n); for (let i = 0; i < n; i++) l[i] = q[i] & 1; g.setAttribute('lim', new THREE.BufferAttribute(l, 1)); } }
    const u32 = k => { const a = new Uint32Array(k); for (let i = 0; i < k; i++) a[i] = B[o + i] | B[o + k + i] << 8 | B[o + 2 * k + i] << 16; o += 4 * k; return a; }, rd = s.w ? u32 : u16;
    const t = s.nt, a = rd(t), b = rd(t), c = rd(t), ix = new (s.w ? Uint32Array : Uint16Array)(t * 3); let x = 0;
    for (let i = 0; i < t; i++) { x += a[i]; ix[i * 3] = x; ix[i * 3 + 1] = x + b[i]; ix[i * 3 + 2] = x + c[i]; }
    g.setIndex(new THREE.BufferAttribute(ix, 1)); if (!s.nn) g.computeVertexNormals();
    m = new THREE.Mesh(g, matSolid(s.c, s.ao, s.li));
  }
  g.boundingBox = new THREE.Box3(new THREE.Vector3(...lo), new THREE.Vector3(bx + ex, by + ey, bz + ez)); g.boundingSphere = g.boundingBox.getBoundingSphere(new THREE.Sphere());
  m.matrixAutoUpdate = false; m.userData.s = s; m.visible = false; s.m = m; radacina.add(m);
}
const LIMITE = {value: 1};
function matSolid(c, ao, li) {
  const m = new THREE.MeshStandardMaterial({color: c, roughness: ao ? .44 : .52, metalness: 0, side: THREE.DoubleSide});
  /* Fața interioară văzută prin tăietură se desenează plat, ca o suprafață secționată. Straturile transparente sunt mai dense la margine, ca o membrană.
     La suprafețele cu relief, `ao` (câtă lumină ajunge în șanț) întunecă și încălzește culoarea, iar `lim` marchează granița dintre arii. */
  m.onBeforeCompile = p => {
    p.uniforms.limite = LIMITE;
    p.fragmentShader = p.fragmentShader.replace('#include <opaque_fragment>', '#include <opaque_fragment>\n if(!gl_FrontFacing) gl_FragColor.rgb = diffuse*.8 + totalEmissiveRadiance;\n if(opacity<.99){ float fr=1.-abs(dot(normal,normalize(vViewPosition))); gl_FragColor.a=min(1.,opacity*(.55+1.9*fr*fr)); }');
    if (!ao) return;
    p.vertexShader = p.vertexShader.replace('#include <common>', '#include <common>\nattribute float ao; varying float vAo;' + (li ? 'attribute float lim; varying float vLim;' : '')).replace('#include <begin_vertex>', '#include <begin_vertex>\n vAo=ao;' + (li ? 'vLim=lim;' : ''));
    p.fragmentShader = p.fragmentShader.replace('#include <common>', '#include <common>\nvarying float vAo;' + (li ? 'varying float vLim; uniform float limite;' : '')).replace('#include <color_fragment>', '#include <color_fragment>\n diffuseColor.rgb*=mix(vec3(.17,.06,.06),vec3(1.),smoothstep(.10,.98,vAo));' + (li ? 'float dl=(1.-vLim)/max(fwidth(vLim),1e-4); diffuseColor.rgb=mix(diffuseColor.rgb,vec3(.05,.42,.50),.8*limite*(1.-smoothstep(.6,1.6,dl))*(1.-smoothstep(.3,.75,fwidth(vLim))));' : '')).replace('#include <roughnessmap_fragment>', '#include <roughnessmap_fragment>\n roughnessFactor=mix(.95,roughnessFactor,vAo);');
  };
  m.customProgramCacheKey = () => ao ? li ? 'aol' : 'ao' : 'plin';
  return m;
}
const NATURAL = {cxf: '#dcb3a2', cxp: '#dcb3a2', cxt: '#dcb3a2', cxo: '#dcb3a2', cxi: '#dcb3a2', cxl: '#dcb3a2', cbl: '#cfa08f', wm: '#efe3d0', bs: '#ead9c4'};
const amestec = (a, b, t) => '#' + new THREE.Color(a).lerp(new THREE.Color(b), t).getHexString();
/* În vederile unde contează țesutul (st.cul), grupurile primesc culoarea lui, iar nucleii hipotalamusului păstrează doar o nuanță din culoarea regiunii. */
const culoare = s => st.nat && (s.ao && NATURAL[s.g] || st.cul && (s.g === 'hy' && !/^hypoth/.test(s.id) ? s.cn ??= amestec(s.c, '#d3a092', .28) : st.cul[s.g])) || s.c;
function matFibre(c) {
  const m = new THREE.ShaderMaterial({clipping: true, uniforms: {cul: {value: new THREE.Color(c)}, op: {value: 1}, em: {value: 0}},
    vertexShader: `attribute vec4 tan; varying vec3 vT; varying float vW;\n#include <clipping_planes_pars_vertex>\nvoid main(){ vT=normalMatrix*tan.xyz; vW=tan.w; vec4 mvPosition=modelViewMatrix*vec4(position,1.); gl_Position=projectionMatrix*mvPosition;\n#include <clipping_planes_vertex>\n}`,
    fragmentShader: `uniform vec3 cul; uniform float op,em; varying vec3 vT; varying float vW;\n#include <clipping_planes_pars_fragment>\nvoid main(){\n#include <clipping_planes_fragment>\n vec3 t=normalize(vT); float d=dot(t,normalize(vec3(-.35,.55,.75))); float l=sqrt(max(0.,1.-d*d)); vec3 c=cul*(.28+.95*pow(l,3.))*(.72+.5*vW)+vec3(.25)*pow(l,24.); c=mix(c,vec3(.17,.78,.65)*(.5+.7*l),em); gl_FragColor=vec4(c,op);\n#include <colorspace_fragment>\n}`});
  return m;
}

/* ---------- vizibilitate ---------- */
const emisfera = s => !CORTEX.includes(s.g) || st.emi.includes(s.s);
const inVedere = s => st.gr.has(s.g) && !st.ascunse.has(s.id) && emisfera(s);
const vizibil = s => st.iso && st.iso.has(s.id) || inVedere(s);
const opac = s => st.ops.get(s.id) ?? st.op[s.g] ?? 1;
/* Arată sau ascunde o listă de structuri. Ce ascunde utilizatorul este ținut minte, ca să poată fi readus. */
function arata(list) {
  for (const g of new Set(list.map(s => s.g))) if (!st.gr.has(g)) { st.gr.add(g); GR[g].forEach(s => st.ascunse.add(s.id)); }
  list.forEach(s => { st.ascunse.delete(s.id); st.scoase.delete(s.id); if (opac(s) < .3) st.ops.set(s.id, 1); }); if (list.length && !list.some(emisfera)) st.emi = 'sd';
}
function ascunde(list) {
  const v = list.filter(inVedere); if (!v.length) return; v.forEach(s => { st.ascunse.add(s.id); st.scoase.add(s.id); st.iso?.delete(s.id); }); st.pasi.push(v); if (st.iso && !st.iso.size) izoleaza(null);
  if (st.sel && !inVedere(st.sel)) { st.sel = null; fisa(); } dupaSchimbare();
}
function dupaSchimbare() { bara(); arbore(); aplica(); }
function readu(tot) { const l = tot ? [...st.scoase].map(i => S.get(i)) : st.pasi.pop() || []; if (tot) { st.pasi = []; if (st.iso) izoleaza(null); } arata(l); dupaSchimbare(); fisa(); }
function bara() {
  st.pasi = st.pasi.map(p => p.filter(s => st.scoase.has(s.id))).filter(p => p.length); const n = st.scoase.size; $('asc-bara').hidden = !n; $('asc-t').textContent = n + (n === 1 ? ' ascunsă' : ' ascunse'); $('b-inapoi').hidden = st.pasi.length < 2;
}
function aplica() {
  for (const g of st.gr) for (const f of FIS[g] || []) if (!fisiere.has(f)) aduce(f);
  const taie = st.sec.ax ? [plan] : null;
  for (const s of LISTA) {
    const m = s.m; if (!m) continue; m.visible = vizibil(s);
    if (!m.visible) continue;
    let o = opac(s); const fant = st.iso && !st.iso.has(s.id); if (fant) o = Math.min(o, m.isLine ? .025 : .06); else if (st.iso) o = 1;
    if (st.sel && st.sel !== s && s.g === 'hy' && st.sel.g === 'hy' && o > .5) o = .42;
    const sel = st.sel === s, inNod = !sel && st.nod && st.nod.set.has(s.id), M = m.material, tr = o < .995;
    if (M.transparent !== tr) { M.transparent = tr; M.side = tr ? THREE.FrontSide : THREE.DoubleSide; M.needsUpdate = true; } M.depthWrite = !tr || o > .6; m.renderOrder = tr ? 5 : 0;
    if (M.uniforms) { M.uniforms.op.value = o; M.uniforms.em.value = sel ? .85 : inNod ? .3 : 0; } else { M.color.set(sel ? '#74e6d3' : culoare(s)); M.opacity = o; M.emissive.set(sel || inNod ? '#1f9c86' : '#000000'); M.emissiveIntensity = sel ? .75 : inNod ? .22 : 0; }
    const cl = taie && !(st.sec.doar && !INVELIS.has(s.g)) ? taie : null; if (M.clippingPlanes !== cl) { const sch = !M.clippingPlanes !== !cl; M.clippingPlanes = cl; if (sch) M.needsUpdate = true; }
    s._o = o;
  }
  if (felie) { const d = st.sec; felie.visible = !!(d.ax && d.ax !== 'c' && d.irm); if (felie.visible) { felie.material.uniforms.et.value = d.et ? 1 : 0; st.cul ? felie.material.uniforms.ton.value.set(.74, .585, .53) : felie.material.uniforms.ton.value.set(1, .97, .95); felie.material.uniforms.sel.value = st.sel ? st.sel.nr : 0; } }
  /* structura aleasă se vede și prin ce o acoperă, ca să găsești un șanț adânc sau un nucleu mic */
  const am = st.sel && st.sel.m; raze.visible = !!(am && am.isMesh && am.visible); if (raze.visible) { raze.geometry = am.geometry; raze.matrix.copy(am.matrix); raze.matrixWorldNeedsUpdate = true; raze.material.clippingPlanes = am.material.clippingPlanes; }
  LIMITE.value = st.limite ? 1 : 0; contor(); alegeEtichete(); aplicaCapace(); redeseneaza();
}
const raze = new THREE.Mesh(new THREE.BufferGeometry(), new THREE.MeshBasicMaterial({color: '#74e6d3', transparent: true, opacity: .34, depthWrite: false, depthFunc: THREE.GreaterDepth, side: THREE.FrontSide}));
raze.matrixAutoUpdate = false; raze.renderOrder = 60; raze.visible = false; raze.frustumCulled = false; scena.add(raze);
let FIS = {};

/* ---------- fața secțiunii prin măduvă ----------
   Fiecare structură închisă primește un capac plan: numărăm în stencil fețele de dincolo de plan,
   iar unde numărul diferă de zero planul trece prin interiorul structurii. */
const capace = new THREE.Group(); capace.visible = false; scena.add(capace); const FATA = {mg: 1, mw: 1, ms: 1, ve: 1};
function capac(s, k) {
  const g = new THREE.Group(), c = {depthWrite: false, depthTest: false, colorWrite: false, stencilWrite: true, stencilFunc: THREE.AlwaysStencilFunc, clippingPlanes: [plan]};
  for (const [side, op] of [[THREE.BackSide, THREE.IncrementWrapStencilOp], [THREE.FrontSide, THREE.DecrementWrapStencilOp]]) {
    const m = new THREE.Mesh(s.m.geometry, new THREE.MeshBasicMaterial({...c, side, stencilFail: op, stencilZFail: op, stencilZPass: op})); m.renderOrder = -900 + k; m.matrixAutoUpdate = false; g.add(m);
  }
  const q = new THREE.Mesh(capac.g ||= new THREE.PlaneGeometry(40, 40), new THREE.MeshBasicMaterial({color: s.c, side: THREE.DoubleSide, stencilWrite: true, stencilRef: 0, stencilFunc: THREE.NotEqualStencilFunc, stencilFail: THREE.ZeroStencilOp, stencilZFail: THREE.ZeroStencilOp, stencilZPass: THREE.ZeroStencilOp, polygonOffset: true, polygonOffsetFactor: 0, polygonOffsetUnits: -k * 2}));
  q.renderOrder = -900 + k + .5; g.add(q); g.userData = {q, s}; capace.add(g); return g;
}
function aplicaCapace() {
  const da = st.sec.ax === 'c'; capace.visible = da; if (!da) return;
  LISTA.forEach((s, i) => {
    if (!s.m || !FATA[s.g] || s.g === 've' && s.id !== 'canalis-centralis') return; const fond = s.g === 'ms', arat = fond ? st.gr.has('mw') || st.gr.has('ms') : s.m.visible && s._o > .3;
    const y = st.sec.p?.y ?? 0, atinge = s.b[1] - 6 <= y && s.b[1] + s.b[4] + 6 >= y; if (!s.cap) { if (!arat || !atinge) return; s.cap = capac(s, fond ? 0 : 1 + i % 800); }
    s.cap.visible = arat && atinge; const q = s.cap.userData.q; q.material.color.set(st.sel === s ? '#74e6d3' : fond ? '#d9c9bd' : s.c); q.position.copy(st.sec.p); q.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), st.sec.n);
  });
}
/* ---------- secțiuni ---------- */
let felie = null, felieP = null, etichete = null, IRM = null;
const LIM = {x: [-72, 72], y: [-108, 76], z: [-76, 82]};
function incarcaIRM() {
  if (felieP) return felieP;
  // Pe dispozitive cu memorie puțină se citește fiecare al doilea voxel (1 mm în loc de 0,5 mm).
  const pas2 = (navigator.deviceMemory || 8) <= 4 ? 2 : 1; inLucru.set('irm', NUMEF.irm); progres();
  felieP = fetch('data/irm.json').then(r => r.json()).then(async j => {
    total += j.marime; progres(); const [X, Y, Z] = j.dim, [nx, ny, nz] = j.dim.map(k => Math.ceil(k / pas2)), n = nx * ny * nz, d = new Uint8Array(n), luat = f => { let u = 0; return octeti(f, k => { primit += k - u; u = k; progres(); }); };
    const per = j.col * j.rand, pz = document.createElement('canvas'); pz.width = j.col * X; pz.height = j.rand * Y; const cx = pz.getContext('2d', {willReadFrequently: true});
    const fis = Array.from({length: j.fis}, (_, f) => luat(`data/irm-${f}.webp`)), pe = luat('data/etichete.bin'); pe.catch(() => {}); fis.forEach(q => q.catch(() => {}));
    for (let f = 0; f < j.fis; f++) {
      const im = await createImageBitmap(new Blob([await fis[f]], {type: 'image/webp'}), {colorSpaceConversion: 'none'}); fis[f] = null; cx.drawImage(im, 0, 0); im.close();
      for (let q = 0; q < per && f * per + q < Z; q++) {
        const z = f * per + q; if (z % pas2) continue; const px = cx.getImageData(q % j.col * X, Math.floor(q / j.col) * Y, X, Y).data; let o = z / pas2 * nx * ny;
        for (let y = 0; y < Y; y += pas2) for (let x = 0, a = y * X * 4; x < X; x += pas2, a += 4 * pas2) d[o++] = px[a];
      }
    }
    pz.width = pz.height = 0; const e = await pe, N = X * Y * Z; etichete = new Uint16Array(n); let o = 0;
    for (let z = 0; z < Z; z += pas2) for (let y = 0; y < Y; y += pas2) for (let x = 0, a = X * (y + Y * z); x < X; x += pas2, a += pas2) etichete[o++] = e[a] | e[N + a] << 8;
    IRM = {org: j.org, dim: [nx, ny, nz], pas: j.pas * pas2};
    const t = new THREE.Data3DTexture(d, nx, ny, nz); t.format = THREE.RedFormat; t.minFilter = t.magFilter = THREE.LinearFilter; t.unpackAlignment = 1; t.needsUpdate = true;
    const q = new THREE.Data3DTexture(etichete, nx, ny, nz); q.format = THREE.RedIntegerFormat; q.type = THREE.UnsignedShortType; q.internalFormat = 'R16UI'; q.minFilter = q.magFilter = THREE.NearestFilter; q.unpackAlignment = 1; q.needsUpdate = true;
    const lut = new Uint8Array(1024 * 4), c = new THREE.Color(); LISTA.forEach((s, i) => { if (i < 1023) { c.set(s.c).convertLinearToSRGB(); lut.set([c.r * 255, c.g * 255, c.b * 255, 255], (i + 1) * 4); } });
    const l = new THREE.DataTexture(lut, 1024, 1); l.needsUpdate = true;
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(12), 3)); g.setIndex([0, 1, 2, 0, 2, 3]);
    felie = new THREE.Mesh(g, new THREE.ShaderMaterial({glslVersion: THREE.GLSL3, side: THREE.DoubleSide, uniforms: {irm: {value: t}, eti: {value: q}, lut: {value: l}, org: {value: new THREE.Vector3(...IRM.org)}, dim: {value: new THREE.Vector3(...IRM.dim)}, pas: {value: IRM.pas}, et: {value: 1}, ton: {value: new THREE.Vector3(1, .97, .95)}, sel: {value: 0}, a: {value: new THREE.Vector3()}, b: {value: new THREE.Vector3()}},
      vertexShader: 'out vec3 p; void main(){ p=position; gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.); }',
      fragmentShader: `precision highp float; precision highp sampler3D; precision highp usampler3D; uniform sampler3D irm; uniform usampler3D eti; uniform sampler2D lut; uniform vec3 org,dim,a,b; uniform float et,sel,pas; uniform vec3 ton; in vec3 p; out vec4 o;
uint L(vec3 q){ ivec3 i=ivec3(floor(q)); if(any(lessThan(i,ivec3(0)))||any(greaterThanEqual(i,ivec3(dim)))) return 0u; return texelFetch(eti,i,0).r; }
void main(){ vec3 q=(p-org)/pas+.5; float t=texture(irm,q/dim).r; uint l=L(q); if(t<.06&&l==0u) discard; vec3 c=vec3(pow(t,1.15))*ton;
 if(et>.5&&l>0u){ vec3 k=texelFetch(lut,ivec2(int(l),0),0).rgb; c=mix(c,k*(.35+.9*t),.55); float h=.5; if(L(q+a*h)!=l||L(q-a*h)!=l||L(q+b*h)!=l||L(q-b*h)!=l) c*=.62; }
 if(sel>.5&&l==uint(sel+.5)) c=mix(c,vec3(.45,.9,.83),.75); o=vec4(pow(c,vec3(2.2)),1.);
 o=linearToOutputTexel(o); }`}));
    felie.matrixAutoUpdate = false; felie.matrix.copy(Tm); felie.matrixWorldNeedsUpdate = true; felie.frustumCulled = false; scena.add(felie);
  }).catch(e => { console.error(e); felieP = null; anunta('Nu am putut încărca imaginea IRM. Încearcă din nou.'); }).finally(() => { inLucru.delete('irm'); progres(); sectiune(); });
  return felieP;
}
const SEG = [];
function axaMaduva(f) { // f in 0..1 de sus in jos -> punct si tangenta
  const y0 = SEG[0].sus - 1, y1 = SEG[SEG.length - 1].jos + 1, y = y0 + (y1 - y0) * f, a = META.ax; let i = 0; while (i < a.length - 2 && a[i + 1][0] < y) i++;
  const t = (y - a[i][0]) / (a[i + 1][0] - a[i][0]), z = a[i][1] + t * (a[i + 1][1] - a[i][1]);
  const j = Math.max(0, i - 1), k = Math.min(a.length - 1, i + 2); return {p: new THREE.Vector3(0, y, z), t: new THREE.Vector3(0, a[k][0] - a[j][0], a[k][1] - a[j][1]).normalize()};
}
function sectiune() {
  const d = st.sec; $('axe').querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.a === d.ax)); $('sec-corp').hidden = !d.ax;
  if (!d.ax) { aplica(); return; }
  $('sec-irm').hidden = d.ax === 'c'; const v = d.v[d.ax], sens = d.inv[d.ax] ? -1 : 1;
  if (d.ax === 'c') {
    const {p, t} = axaMaduva(v); plan.setFromNormalAndCoplanarPoint(t.clone().multiplyScalar(-sens), p); d.p = p; d.n = plan.normal.clone().negate();
    const s = SEG.find(s => p.y <= s.sus && p.y >= s.jos) || SEG.reduce((a, b) => Math.abs(b.mij - p.y) < Math.abs(a.mij - p.y) ? b : a); $('poz-t').textContent = 'segment ' + s.nume; $('poz').value = Math.round(v * 1000);
    $('sec-nota').textContent = 'Planul este perpendicular pe măduvă la nivelul ales. Tracturile provin din șablonul PAM50.';
  } else {
    const i = 'xyz'.indexOf(d.ax), e = Ti.elements, n = new THREE.Vector3(e[i], e[4 + i], e[8 + i]), L = n.length(); n.divideScalar(L);
    plan.normal.copy(n).multiplyScalar(sens * (d.ax === 'x' ? -1 : d.ax === 'y' ? -1 : -1)); const s = Math.sign(plan.normal.dot(n)); plan.constant = s * (e[12 + i] - v) / L; d.n = plan.normal.clone().negate();
    $('poz').value = Math.round((v - LIM[d.ax][0]) / (LIM[d.ax][1] - LIM[d.ax][0]) * 1000);
    $('poz-t').textContent = d.ax === 'x' ? (v === 0 ? 'linia mediană' : Math.abs(v) + ' mm ' + (v < 0 ? 'la stânga' : 'la dreapta')) : d.ax.toUpperCase() + ' = ' + v + ' mm (MNI)';
    $('sec-nota').textContent = 'Atinge o zonă colorată ca să afli ce structură este. În această imagine substanța cenușie este mai deschisă decât cea albă.';
    if (d.irm && !felie) incarcaIRM();
    if (felie) {
      const lo = IRM.org.map(x => x - .2), hi = IRM.org.map((x, k) => x + (IRM.dim[k] - 1) * IRM.pas + .2), a = (i + 1) % 3, b = (i + 2) % 3, P = felie.geometry.attributes.position, w = v + .06 * -s;
      [[lo[a], lo[b]], [hi[a], lo[b]], [hi[a], hi[b]], [lo[a], hi[b]]].forEach((q, k) => { const c = [0, 0, 0]; c[i] = w; c[a] = q[0]; c[b] = q[1]; P.setXYZ(k, ...c); }); P.needsUpdate = true; felie.geometry.computeBoundingSphere(); felie.geometry.computeBoundingBox();
      const U = felie.material.uniforms; U.a.value.set(0, 0, 0).setComponent(a, 1); U.b.value.set(0, 0, 0).setComponent(b, 1);
    }
    const c = [0, -18, 4]; c[i] = v; d.p = new THREE.Vector3(...c).applyMatrix4(Tm);
  }
  aplica();
}
function privesteSectiunea() { const d = st.sec; if (!d.ax) return; const z = panouLiber(), k = 2 * Math.tan(cam.fov * Math.PI / 360) / innerHeight, [lat, inalt] = {x: [205, 215], y: [165, 200], z: [165, 205], c: [20, 22]}[d.ax]; const dist = Math.max(lat / (z.w * k), inalt / (z.h * k)); const sus = d.ax === 'c' || d.ax === 'z' ? new THREE.Vector3(0, 0, 1) : new THREE.Vector3(0, 1, 0); const dir = d.n.clone(); dir.addScaledVector(sus, -.03).normalize(); mergi(d.p.clone(), dir, dist); }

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
  if (murdar) { murdar = false; masoara(t); const d = cam.position.distanceTo(ctl.target); cam.near = Math.max(.5, d / 60); cam.far = d + 4000; cam.updateProjectionMatrix(); R.render(scena, cam); orientare(); puneEtichete(); verificaAcoperite(); scara(d); }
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
  const ok = LISTA.filter(s => s.m && s.m.visible && (!st.iso || st.iso.has(s.id)) && (s._o ?? 1) > .3).map(s => s.m); const h = raza.intersectObjects(ok, false).filter(i => !i.object.material.clippingPlanes || plan.distanceToPoint(i.point) >= -.01);
  if (st.sec.ax === 'c') { // punctul de pe planul secțiunii este în interiorul structurii dacă raza o mai traversează de un număr impar de ori
    const q = raza.ray.intersectPlane(plan, new THREE.Vector3()), dq = q && q.distanceTo(raza.ray.origin); const nr = new Map();
    if (q && (!h[0] || h[0].distance > dq - .02)) { for (const i of raza.intersectObjects(ok.filter(m => FATA[m.userData.s.g]), false)) if (i.distance > dq) nr.set(i.object, (nr.get(i.object) || 0) + 1); for (const [m, n] of nr) if (n % 2 && m.userData.s.g !== 'ms') return m.userData.s; }
  }
  let f = null; if (felie && felie.visible) { const q = raza.intersectObject(felie, false)[0]; if (q) { const m = q.point.clone().applyMatrix4(Ti), [nx, ny, nz] = IRM.dim, i = [0, 1, 2].map(k => Math.round((m.getComponent(k) - IRM.org[k]) / IRM.pas)); if (i.every((v, k) => v >= 0 && v < IRM.dim[k])) { const n = etichete[i[0] + nx * (i[1] + ny * i[2])]; if (n && (!h[0] || q.distance <= h[0].distance + .3)) f = LISTA[n - 1]; else if (!n && h[0] && q.distance < h[0].distance && felie.material.uniforms.irm.value.image.data[i[0] + nx * (i[1] + ny * i[2])] > 25) return null; } } }
  return f || (h[0] ? h[0].object.userData.s : null);
}
let jos = null; const degete = new Set();
cv.addEventListener('pointerdown', e => { degete.add(e.pointerId); jos = degete.size === 1 ? {x: e.clientX, y: e.clientY, t: performance.now()} : null; $('eticheta').hidden = true; zbor = null; });
const ridicat = e => degete.delete(e.pointerId); cv.addEventListener('pointercancel', ridicat);
cv.addEventListener('pointerup', e => { ridicat(e); if (!jos || Math.hypot(e.clientX - jos.x, e.clientY - jos.y) > 6 || performance.now() - jos.t > 600) return; const s = sub(e.clientX, e.clientY); selecteaza(s, false); });
let th = 0; cv.addEventListener('pointermove', e => { clearTimeout(th); if (e.pointerType !== 'mouse' || e.buttons || costHover > 60) { $('eticheta').hidden = true; return; } const {clientX: x, clientY: y} = e; th = setTimeout(() => { const t0 = performance.now(), s = sub(x, y), t = $('eticheta'); costHover = costHover * .7 + (performance.now() - t0) * .3; t.hidden = !s; if (s) { t.textContent = numeComplet(s); t.style.left = Math.min(x + 14, innerWidth - 290) + 'px'; t.style.top = Math.max(4, y - 34) + 'px'; } }, 70); });
cv.addEventListener('pointerleave', () => { clearTimeout(th); $('eticheta').hidden = true; });
const numeComplet = s => s.ro + (LAT[s.s] ? ' · ' + LAT[s.s] : '');

async function selecteaza(s, zboara = true) {
  st.sel = s || null; st.nod = null;
  if (s) {
    if (!inVedere(s)) { arata([s]); if (!emisfera(s)) st.emi = 'sd'; bara(); arbore(); } else if (opac(s) < .3) st.ops.set(s.id, 1);
    try { history.replaceState(null, '', '#' + s.id); } catch (e) {}
  } else try { history.replaceState(null, '', location.pathname + location.search); } catch (e) {}
  fisa(); aplica(); if (s && zboara) { await aduce(s.f); if (st.sel === s) incadreaza([s], null, s.b[3] + s.b[4] + s.b[5] > 200 ? 1.1 : 2.6); } else dimensiune();
}
function izoleaza(ids, nume) { st.iso = ids; $('iso-bara').hidden = !ids; if (ids) $('iso-bara').firstElementChild.textContent = 'Izolat: ' + nume; aplica(); }
const bt = (t, fn, cls = '') => el('button', {type: 'button', textContent: t, onclick: fn, className: cls});
const nrS = n => n === 1 ? 'o structură' : n + (n % 100 < 20 && n % 100 > 0 ? '' : ' de') + ' structuri';
function drum(id) { const l = lant(id); return el('nav', {className: 'drum', ariaLabel: 'Face parte din'}, ...l.map(n => bt(n.nume, () => fisaNod(n)))); }
const inchide = () => el('button', {type: 'button', className: 'x', textContent: '×', ariaLabel: 'Închide fișa', onclick: () => selecteaza(null)});
function fisa() {
  const s = st.sel, f = $('fisa'); if (!s && st.nod) return; f.hidden = !s; if (!s) { f.replaceChildren(); return; } if (mobil.matches) panou(null);
  const pr = PRECIZIE[s.fid], per = LISTA.find(x => x !== s && x.la === s.la && x.g === s.g && x.s !== 'v' && s.s && s.s !== 'v'), l = lant(s.in), par = l[l.length - 1], org = l.findLast(n => n.o) || par;
  const but = el('div', {className: 'butoane'}, bt('Ascunde', () => ascunde([s])), bt(st.iso?.has(s.id) ? 'Arată și restul' : 'Izolează', () => { st.iso?.has(s.id) ? izoleaza(null) : izoleaza(new Set([s.id]), numeComplet(s)); fisa(); }), bt('Centrează', () => incadreaza([s], null, 1.8)));
  if (per) but.append(bt('Partea ' + (per.s === 's' ? 'stângă' : 'dreaptă'), () => selecteaza(per)));
  const tot = el('div', {className: 'butoane'}, ...[...new Set([par, org])].map(n => bt('Ascunde tot: ' + n.nume, () => ascunde(n.toate), 'lat')));
  const dl = el('dl'); const r = (a, b) => dl.append(el('dt', {textContent: a}), el('dd', {textContent: b}));
  if (s.vol) r('Volum în sursă', s.vol.toLocaleString('ro') + ' mm³'); if (s.cnt) r('Linii de flux', String(s.cnt)); if (ENCEFAL.has(s.g)) r('Centru MNI', s.p.join(', ') + ' mm'); if (s.cp) r('Curs, pagina', s.cp.join(', ')); r('Sursă', SURSA[s.src]); r('Identificator', s.id);
  const p = el('p', {className: 'prec'}, el('b'), el('span', {textContent: pr[1]})); p.style.setProperty('--cul', pr[0]);
  f.replaceChildren(inchide(), drum(s.in), el('h2', {textContent: s.ro}), el('p', {className: 'la', textContent: s.la + (LAT[s.s] ? ', ' + LAT[s.s] : '')}), ...(s.n ? [el('p', {textContent: s.n})] : []), but, tot, p, dl); f.scrollTop = 0;
}
/* fișa unui întreg: cerebelul, un lob, hipotalamusul… */
function fisaNod(n) {
  st.sel = null; n.set ||= new Set(n.toate.map(s => s.id)); st.nod = n; const f = $('fisa'); f.hidden = false; if (mobil.matches) panou(null); if (!n.toate.some(inVedere)) { arata(n.toate); bara(); arbore(); }
  const li = [...n.copii.map(c => bt(c.nume, () => fisaNod(c))), ...n.ale.filter(s => !s.asc).map(s => bt(numeComplet(s), () => selecteaza(s, false)))];
  f.replaceChildren(inchide(), ...(n.p ? [drum(n.p)] : []), el('h2', {textContent: n.nume}), el('p', {className: 'la', textContent: 'Întreg format din ' + nrS(n.toate.length)}),
    el('div', {className: 'butoane'}, bt('Ascunde tot', () => { ascunde(n.toate); st.nod = null; f.hidden = true; aplica(); dimensiune(); }), bt('Izolează', () => { izoleaza(new Set(n.set), n.nume); }), bt('Centrează', () => incadreaza(n.toate, null, 1.05))), el('h3', {textContent: 'Părți'}), el('div', {className: 'parti'}, ...li)); f.scrollTop = 0; aplica(); dimensiune();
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
function comuta(l) { l.some(inVedere) ? ascunde(l) : (arata(l), st.nod = null, dupaSchimbare()); }
function rand(cheie, nume, l, info) { // un rând din listă: comutator, nume, câte se văd
  const v = l.filter(inVedere).length, on = v === 0 ? 'false' : v === l.length || l.every(s => inVedere(s) || !emisfera(s)) ? 'true' : 'mixed', des = deschise.has(cheie);
  const c = el('button', {type: 'button', className: 'com', role: 'switch', ariaChecked: String(v > 0), ariaLabel: (v ? 'Ascunde ' : 'Arată ') + nume, onclick: () => comuta(l)}, el('span')); c.dataset.s = on; c.style.setProperty('--cul', st.nat && l[0]?.ao && NATURAL[l[0].g] || l[0]?.c || '#74e6d3');
  const d = el('button', {type: 'button', className: 'des', ariaExpanded: String(des), onclick: () => { des ? deschise.delete(cheie) : deschise.add(cheie); arbore(); }}, el('span', {textContent: nume}), el('small', {textContent: v && v < l.length ? v + '/' + l.length : l.length})); c.dataset.k = 'c' + cheie; d.dataset.k = 'd' + cheie; return el('div', {className: 'cap' + (v ? '' : ' st')}, c, d);
}
function ramura(n, nivel) {
  const box = el('div', {className: 'ram n' + nivel}, rand(n.id, n.nume, n.toate)); if (!deschise.has(n.id)) return box; const q = el('div', {className: 'sub'}); box.append(q);
  if (n.toate.length) { const o = el('input', {type: 'range', min: 5, max: 100, value: Math.round(opac(n.toate.find(inVedere) || n.toate[0]) * 100), ariaLabel: 'Opacitate ' + n.nume, oninput: e => { n.toate.forEach(s => st.ops.set(s.id, e.target.value / 100)); aplica(); }}); q.append(el('label', {className: 'opac'}, 'Opacitate', o)); }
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
function contor() { let n = 0; const c = CIFRE.map(() => 0); for (const s of LISTA) if (vizibil(s)) { n++; CIFRE.forEach(([, r], i) => r.test(s.g) && c[i]++); } $('cifre').replaceChildren(...CIFRE.map(([t], i) => el('div', {}, el('dt', {textContent: t}), el('dd', {textContent: c[i], className: c[i] ? '' : 'z'})))); $('nr-viz').textContent = n.toLocaleString('ro'); $('nr-tot').textContent = LISTA.length.toLocaleString('ro'); }

/* ---------- etichete cu nume lângă structuri ---------- */
let ETI = []; const SVGN = 'http://www.w3.org/2000/svg';
const scurt = t => (t = t.replace(/\s*\(.*?\)/g, '').replace(/^Nucleul (hipotalamic )?/, '').replace(/^Aria hipotalamică /, 'Aria ').replace(/^Substanța albă a cerebelului$/, 'Arborele vieții'), t[0].toUpperCase() + t.slice(1));
function ancora(s) { // punctul de pe structură de care se leagă eticheta
  if (s.anc) return s.anc; const c = new THREE.Vector3(s.b[0] + s.b[3] / 2, s.b[1] + s.b[4] / 2, s.b[2] + s.b[5] / 2), g = !st.repere?.includes(s.id) && s.m?.geometry; if (!g) return {p: c}; const P = g.attributes.position.array, N = g.attributes.normal, A = g.attributes.ao; let b = 1e9, k = 0;
  const q = c.clone(); if (A) { const f = LISTA.filter(x => x.g.slice(0, 2) === s.g.slice(0, 2)), K = f.reduce((v, x) => v.add(new THREE.Vector3(x.b[0] + x.b[3] / 2, x.b[1] + x.b[4] / 2, x.b[2] + x.b[5] / 2)), new THREE.Vector3()).divideScalar(f.length); q.sub(K).multiplyScalar(1.7).add(K); }
  for (let i = 0; i < P.length / 3; i++) { const d = (P[i * 3] - q.x) ** 2 + (P[i * 3 + 1] - q.y) ** 2 + (P[i * 3 + 2] - q.z) ** 2 + (A && A.getX(i) < .75 ? 400 : 0); if (d < b) { b = d; k = i; } }
  return s.anc = {p: A ? new THREE.Vector3(P[k * 3], P[k * 3 + 1], P[k * 3 + 2]) : new THREE.Vector3(P[k * 3], P[k * 3 + 1], P[k * 3 + 2]).lerp(c, .5), n: A && N ? new THREE.Vector3(N.getX(k), N.getY(k), N.getZ(k)) : null};
}
let cheieE = '';
function alegeEtichete() {
  let l = []; if (st.nume) { if (st.nod) l = st.nod.toate.filter(s => vizibil(s) && !s.ln); else if (st.et) l = LISTA.filter(s => s.m && vizibil(s) && !s.ln && st.et(s)); if (!st.nod && st.repere && st.sec.ax === 'x') l = l.concat(st.repere.map(i => S.get(i))); }
  const max = mobil.matches ? 14 : 24; if (l.length > max) l = l.map(s => [s, s.b[3] * s.b[4] * s.b[5]]).sort((a, b) => b[1] - a[1]).slice(0, max).map(x => x[0]); l = l.filter(s => s.m && opac(s) > .15 || st.repere?.includes(s.id));
  const ch = l.map(s => s.id).join(); if (ch === cheieE) return; cheieE = ch; const sv = $('linii'); sv.replaceChildren();
  $('nume').replaceChildren(...(ETI = l.map(s => { const b = bt(scurt(s.ro), () => selecteaza(s, false)), g = document.createElementNS(SVGN, 'polyline'), c = document.createElementNS(SVGN, 'circle'); c.setAttribute('r', 2.5); sv.append(g, c); b.title = numeComplet(s); b.style.setProperty('--cul', culoare(s)); return {s, b, g, c, l: 0}; })).map(e => e.b)); ETI.forEach(e => e.w = e.b.offsetWidth);
}
const pv = new THREE.Vector3(), pn = new THREE.Vector3();
function puneEtichete() {
  if (!ETI.length) return; const z = panouLiber(), cx = innerWidth / 2 + z.x, cy = innerHeight / 2 - z.y, x0 = cx - z.w / 2 + 10, x1 = cx + z.w / 2 - 10, y0 = cy - z.h / 2 + 24, y1 = cy + z.h / 2 - 18, H = mobil.matches ? 25 : 27, viz = [];
  for (const e of ETI) { const a = ancora(e.s); pv.copy(a.p); let ok = !e.acop; if (a.n) { pn.copy(cam.position).sub(a.p).normalize(); ok = ok && pn.dot(a.n) > .15; } pv.project(cam); ok = ok && pv.z < 1 && Math.abs(pv.x) < 1.2 && Math.abs(pv.y) < 1.2; e.x = (pv.x + 1) / 2 * innerWidth; e.y = (1 - pv.y) / 2 * innerHeight; e.b.hidden = !ok; e.g.style.display = e.c.style.display = ok ? '' : 'none'; if (ok) viz.push(e); }
  viz.sort((a, b) => a.x - b.x); const m = viz.length >> 1; const col = [viz.slice(0, m), viz.slice(m)];
  col.forEach((l, d) => { l.sort((a, b) => a.y - b.y); const n = l.length; if (!n) return; let y = Math.max(y0, Math.min(y1 - (n - 1) * H, l.reduce((t, e) => t + e.y, 0) / n - (n - 1) * H / 2)); const h = Math.min(H * 1.5, Math.max(H, (l[n - 1].y - l[0].y) / Math.max(1, n - 1))); if (h > H) y = Math.max(y0, Math.min(y1 - (n - 1) * h, y - (n - 1) * (h - H) / 2));
    const xm = d ? Math.min(x1, Math.max(...l.map(e => e.x)) + Math.min(170, z.w * .3) + 60) : Math.max(x0, Math.min(...l.map(e => e.x)) - Math.min(170, z.w * .3) - 60);
    l.forEach((e, i) => { const yy = y + i * h, xe = d ? xm - e.w : xm + e.w, k = d ? xe - 14 : xe + 14; e.b.style.transform = `translate(${Math.round(d ? xm - e.w : xm)}px,${Math.round(yy - 12)}px)`; e.g.setAttribute('points', `${xe + (d ? -3 : 3)},${yy} ${k},${yy} ${e.x.toFixed(1)},${e.y.toFixed(1)}`); e.c.setAttribute('cx', e.x.toFixed(1)); e.c.setAttribute('cy', e.y.toFixed(1)); }); });
}
/* după ce imaginea se oprește, scoatem etichetele al căror punct este acoperit de altă structură */
let tAc = 0; const razaE = new THREE.Raycaster();
function verificaAcoperite() {
  clearTimeout(tAc); if (!ETI.length) return; tAc = setTimeout(() => {
    const ob = LISTA.filter(s => s.m && s.m.isMesh && s.m.visible && (s._o ?? 1) > .5 && !s.m.material.clippingPlanes).map(s => s.m); let sch = false;
    for (const e of ETI) { const a = e.s.anc; if (!a) continue; const d = a.p.clone().sub(cam.position), L = d.length(); razaE.set(cam.position, d.divideScalar(L)); razaE.far = L - 1.5; const h = razaE.intersectObjects(ob, false).some(i => i.object !== e.s.m && (a.n || INVELIS.has(i.object.userData.s.g))); if (!!e.acop !== h) { e.acop = h; sch = true; } }
    if (sch) puneEtichete(); }, 220);
}
/* scara grafică, valabilă în planul din centrul imaginii */
let scr = 0; function scara(d) { const mm = d * 2 * Math.tan(cam.fov * Math.PI / 360) / innerHeight; let v = 1; for (const q of [1, 2, 5, 10, 20, 50, 100, 200, 500]) if (q / mm < 130) v = q; const w = Math.round(v / mm); if (w !== scr) { scr = w; $('scara').style.width = w + 'px'; $('scara-t').textContent = v >= 10 ? v / 10 + ' cm' : v + ' mm'; } }

$('emisfere').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; st.emi = b.dataset.e; arbore(); aplica(); });
$('culori').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; st.nat = b.dataset.n === '1'; arbore(); aplica(); });
$('axe').addEventListener('click', e => { const b = e.target.closest('button'); if (!b) return; const ax = b.dataset.a; st.sec.ax = ax; if (ax === 'c') { ['ms'].forEach(g => st.gr.delete(g)); ['mg', 'mw', 'pr'].forEach(g => { st.gr.add(g); st.op[g] = 1; }); arbore(); } sectiune(); if (ax) privesteSectiunea(); });
$('poz').addEventListener('input', e => { const d = st.sec, f = e.target.value / 1000; d.v[d.ax] = d.ax === 'c' ? f : Math.round(LIM[d.ax][0] + f * (LIM[d.ax][1] - LIM[d.ax][0])); const p0 = d.p?.clone(); sectiune(); if (d.ax === 'c' && p0) { const q = d.p.clone().sub(p0); cam.position.add(q); ctl.target.add(q); } });
$('b-priveste').onclick = privesteSectiunea; $('b-intoarce').onclick = () => { const d = st.sec; d.inv[d.ax] = !d.inv[d.ax]; sectiune(); privesteSectiunea(); };
$('c-irm').onchange = e => { st.sec.irm = e.target.checked; sectiune(); }; $('c-et').onchange = e => { st.sec.et = e.target.checked; aplica(); }; $('c-inv').onchange = e => { st.sec.doar = e.target.checked; aplica(); };
$('b-iso-x').onclick = () => { izoleaza(null); fisa(); };

function cauta() {
  const q = norm($('q').value.trim()).split(/\s+/).filter(Boolean); const r = q.length ? LISTA.filter(s => q.every(w => s.cheie.includes(w))).map(s => [s, (norm(s.ro).startsWith(q[0]) ? 0 : 2) + (s.cheie.split(/[^a-z0-9]+/).includes(q[0]) ? 0 : 1) + s.ro.length / 200]).sort((a, b) => a[1] - b[1]).slice(0, 60).map(x => x[0]) : [];
  const N = q.length ? [...NOD.values()].filter(n => q.every(w => norm(n.nume).includes(w))).slice(0, 6) : []; $('rez').hidden = !q.length;
  $('rez').replaceChildren(...N.map(n => el('li', {}, el('button', {type: 'button', onclick: () => { fisaNod(n); incadreaza(n.toate, null, 1.05); }}, n.nume, el('small', {textContent: 'Întreg, ' + nrS(n.toate.length)})))), ...(q.length && !r.length && !N.length ? [el('li', {className: 'nota', textContent: 'Nicio structură cu acest nume. Încearcă termenul latin sau doar o parte din cuvânt.'})] : r.map(s => el('li', {}, el('button', {type: 'button', onclick: () => selecteaza(s)}, numeComplet(s), el('small', {textContent: s.la}))))));
}
$('q').addEventListener('input', cauta); $('rez').addEventListener('click', () => { if (!mobil.matches) { $('q').value = ''; cauta(); } });
addEventListener('pointerdown', e => { if (!mobil.matches && !e.target.closest('#p-cauta')) $('rez').hidden = true; }); $('q').addEventListener('focus', cauta);

/* ---------- vederi ---------- */
const V3 = (x, y, z) => new THREE.Vector3(x, y, z);
const LIMBIC = /^(cingulum|fornix|fibrae-fornicis|corpus-mammillare|gyrus-cinguli|isthmus|gyrus-parahip|area-subcallosa|stria-terminalis|nuclei-septales|commissura-fornicis|alveus|nucleus-anteroventralis|fimbria)/;
const VEDERI = [
  ['Ansamblu deschis', 'Emisfera dreaptă, cu nucleii și ventriculii la vedere', {gr: [...CORTEX, 'bg', 'am', 'hp', 'th', 'di', 'hy', 've', 'bs', 'cbl', 'wm', 'nc', 'ms', 'pr'], emi: 'd', dir: V3(.86, .16, .5), pe: ['cxf', 'cxo', 'cxp', 'cbl', 'bs'], fara: s => s.g === 'wm' && s.s !== 'd'}],
  ['Suprafața encefalului', 'Girusuri, șanțuri, cerebel, trunchi', {gr: [...CORTEX, 'cbl', 'bs'], dir: V3(.92, .22, .34), pe: ['cxf', 'cxo', 'cxt', 'bs'], z: .8}],
  ['Substanța albă și cerebelul', 'Fără scoarță: coroana radiată, arborele vieții', {gr: ['wm', 'cbn', 'bs', 'cbl'], emi: 'sd', dir: V3(.9, .25, .4), pe: ['wm', 'bs'], z: .8, fara: s => s.g === 'cbl' && !/arbor-vitae/.test(s.id)}],
  ['Nuclei bazali și talamus', 'Prin cortexul transparent', {gr: [...CORTEX, 'bg', 'th', 'di', 'hy', 'bn'], op: {cx: .08}, dir: V3(.6, .28, .75), pe: ['bg', 'th', 'bn'], fara: s => s.id.startsWith('nucleus-olivaris')}],
  ['Sistemul limbic', 'Hipocamp, amigdală, fornix, cingulum', {gr: [...CORTEX, 'hp', 'am', 'th', 'di', 'hy', 'wa', 'bg', 'wc'], op: {cx: .07}, dir: V3(.85, .25, .45), pe: ['hp', 'am', 'th'], iso: s => LIMBIC.test(s.id) || s.g === 'hp' || s.g === 'am', f: 1.7}],
  ['Hipotalamusul', 'Nucleii din stânga, așezați în fața secțiunii mediane reale', {gr: ['hy', 'di'], sec: ['x', 3], et0: false, ops: {'hypothalamus-s': .2, 'area-hypothalamica-lateralis-s': .3, adenohypophysis: .55, neurohypophysis: .55}, cul: {di: '#d9a48f', hy: '#d8a894'}, dir: V3(.97, .1, .24), pe: ['hy'], z: 1.35, et: s => s.g === 'hy' && !/^hypothalamus/.test(s.id) || /^(neurohypophysis|adenohypophysis)$/.test(s.id), repere: ['chiasma-opticum', 'commissura-anterior'], fara: s => s.g === 'hy' && s.s !== 's' || s.g === 'di' && !/hypophysis/.test(s.id)}],
  ['Căile substanței albe', 'Proiecție, asociație, comisuri', {gr: ['wp', 'wa', 'wc', 'wk', 'bs'], op: {bs: .25}, dir: V3(.8, .25, .55), pe: ['wp', 'wa', 'wc']}],
  ['Ventriculii', 'Cavitățile și plexul coroid', {gr: [...CORTEX, 've', 'bs', 'cbl'], op: {cx: .07, bs: .16, cbl: .08}, dir: V3(.75, .3, .6), pe: ['ve'], sari: 'canalis-centralis', f: 1.1}],
  ['Trunchi și nervi cranieni', 'Nucleii III-XII și emergențele', {gr: ['bs', 'bn', 'cn', 'nc', 'th'], op: {bs: .4, th: .35}, dir: V3(.35, -.1, .93), pe: ['bs', 'th'], f: 1.35}],
  ['Arterele creierului', 'Cercul Willis, văzut de jos', {gr: ['ar', ...CORTEX, 'bs', 'cbl', 'nc'], op: {cx: .22, cbl: .3, bs: .75}, dir: V3(.12, -.86, .5), pe: ['bs', 'cxt', 'cxo'], fara: s => s.g === 'nc' && !/^(nervus-opticus|tractus-opticus|nervus-oculomotorius|nervus-abducens|nervus-trochlearis)/.test(s.id)}],
  ['Dura mater și sinusurile', 'Coasa, cortul, drenajul venos', {gr: ['me', 'vn', 'bs', 'sk'], op: {sk: .1, me: .85}, dir: V3(.8, .4, -.45), pe: ['sk']}],
  ['Măduva în secțiune', 'Tracturi și coarne la C6', {gr: ['mg', 'mw', 'pr'], sec: ['c', .19]}],
  ['Secțiune coronală cu IRM', 'Structuri numite pe imagine', {gr: [...CORTEX, 'bg', 'am', 'hp', 'th', 'di', 'hy', 've', 'bs', 'bn', 'cbl', 'cbn'], sec: ['y', -18]}],
  ['Sistemul nervos periferic', 'Plexuri și nervi, pe schelet', {gr: ['nc', 'pr', 'pb', 'pi', 'pl', 'ps', 'sy', 'ms', 'sk', 'sv', 'so', 'bs', 'cbl', ...CORTEX], op: {sk: .14, sv: .22, so: .22}, dir: V3(.25, .04, .97), pe: ['so', 'sk']}],
];
function vederi() { $('vederi').replaceChildren(...VEDERI.map(([n, d], i) => el('button', {type: 'button', title: d, ariaPressed: String(st.baza === i), onclick: () => vedere(i)}, el('b', {textContent: n}), el('small', {textContent: d})))); $('vederi').children[st.baza]?.scrollIntoView({block: 'nearest', inline: 'nearest'}); }
function vedere(i, faraPanou) {
  const v = VEDERI[i][2]; st.vedere = i; st.gr = new Set(v.gr); st.op = {}; st.ops = new Map(Object.entries(v.ops || {})); st.baza = i; st.nod = null; st.scoase.clear(); st.pasi = []; bara(); st.et = v.et || null; st.cul = v.cul || null; st.ascunse.clear(); LISTA.forEach(s => s.asc && st.ascunse.add(s.id)); if (v.fara) LISTA.forEach(s => v.fara(s) && st.ascunse.add(s.id)); if (!v.gr.includes('mg')) st.ascunse.add('canalis-centralis'); st.emi = v.emi || 'sd'; st.sel = null; st.iso = null; $('iso-bara').hidden = true; fisa();
  for (const [k, o] of Object.entries(v.op || {})) (k === 'cx' ? CORTEX : [k]).forEach(g => st.op[g] = o);
  st.sec.ax = ''; st.repere = v.repere || null; if (v.sec) { st.sec.ax = v.sec[0]; st.sec.v[v.sec[0]] = v.sec[1]; st.sec.inv[v.sec[0]] = !!v.inv; st.sec.irm = true; $('c-irm').checked = true; } st.sec.et = v.et0 ?? true; $('c-et').checked = st.sec.et; if (v.iso) izoleaza(new Set(LISTA.filter(v.iso).map(s => s.id)), 'sistemul limbic');
  if (mobil.matches && !faraPanou) panou(null); vederi(); arbore(); sectiune();
  if (v.sec && !v.dir) privesteSectiunea(); else incadreaza(LISTA.filter(s => (v.iso ? st.iso.has(s.id) : v.pe.includes(s.g)) && s.id !== v.sari), v.dir, v.z || 1);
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
<li>Măduvă: ${a('PAM50', 'https://pubmed.ncbi.nlm.nih.gov/29061527/')}, De Leener și colab. 2018.</li>
<li>Șablonul comun în care sunt aduse toate: ICBM 152 2009c, © 1993-2004 Louis Collins, McConnell Brain Imaging Centre, McGill University.</li></ul>
<h3>Cât de sigur este fiecare lucru</h3><ul>${Object.values(PRECIZIE).map(p => `<li>${p[1]}</li>`).join('')}</ul>
<h3>Ce lipsește sau este simplificat</h3><ul>
<li>Plexul cervical și nervul frenic nu există în sursă. Nici ramurile posterioare ale nervilor spinali.</li>
<li>Nucleii hipotalamusului vin din media a 990 de persoane și sunt potriviți la peretele ventriculului III. Forma lor este netezită, iar între ei este lăsat puțin spațiu ca să se distingă; țesutul transparent din jur este cel din creierul scanat. La RMN limitele dintre ei nu se văd toate direct, deci unele sunt deduse din repere. Aria preoptică laterală și eminența mediană nu sunt separate.</li>
<li>Nucleii nervilor cranieni au poziție orientativă și formă simplificată. Nucleii trigeminali lipsesc.</li>
<li>Arahnoida, pia mater, cisternele, arterele spinale posterioare și venele profunde ale creierului nu sunt modelate.</li>
<li>Foliile cerebelului sunt reconstruite din lamele de substanță albă văzute la IRM și netezite de-a lungul lor. Șanțurile foarte fine dintre folii nu se văd toate.</li>
<li>Scoarța și cerebelul aparțin unei singure persoane, deci forma șanțurilor diferă de la om la om. Limitele dintre arii sunt trasate automat și pot greși cu câțiva milimetri, mai ales la șanțurile mici.</li>
<li>Partea de jos a bulbului a fost îndoită în piesa scanată și este completată după alt atlas. Subcâmpurile hipocampului și nucleii talamici vin dintr-un creier mediu și nu urmează perfect imaginea.</li>
<li>Corpul este al unui singur bărbat adult. Trunchiul, nervii și vasele din craniu au fost deplasate cu aproximativ 1 cm ca să se potrivească cu IRM.</li></ul>
<form method="dialog"><button>Închide</button></form>`; $('surse').showModal();
}
$('b-surse').onclick = surse; $('surse').addEventListener('click', e => { if (e.target === $('surse')) $('surse').close(); });
addEventListener('keydown', e => { if (e.key === 'Escape' && !$('surse').open) { if (st.sel || st.nod) selecteaza(null); else if (st.iso) izoleaza(null); } if (e.key === '/' && document.activeElement !== $('q')) { e.preventDefault(); panou('cauta'); $('q').focus(); } });
addEventListener('resize', () => { cheieE = ''; alegeEtichete(); dimensiune(); }); new ResizeObserver(dimensiune).observe(cv); new ResizeObserver(() => document.documentElement.style.setProperty('--sec-h', $('p-sectiune').offsetHeight + 'px')).observe($('p-sectiune')); cv.addEventListener('webglcontextrestored', () => aplica());
const dinHash = () => { const s = S.get(decodeURIComponent(location.hash.slice(1))); if (s && s !== st.sel) selecteaza(s); return s; };
addEventListener('hashchange', dinHash);

/* ---------- pornire ---------- */
try {
  const j = await (await fetch('data/atlas.json')).json(); META = j.meta; LISTA = j.structuri;
  const t = META.T; Tm = new THREE.Matrix4().set(...t.slice(0, 4), ...t.slice(4, 8), ...t.slice(8, 12), 0, 0, 0, 1); Ti = Tm.clone().invert();
  LISTA.forEach((s, i) => { s.nr = i + 1; S.set(s.id, s); s.cheie = norm(s.ro + ' ' + s.la + ' ' + (LAT[s.s] || '') + ' ' + s.id); (FIS[s.g] ??= new Set()).add(s.f); if (s.g === 'ms') SEG.push({nume: s.la.split(' ').pop(), sus: s.b[1] + s.b[4], jos: s.b[1], mij: s.b[1] + s.b[4] / 2}); }); SEG.sort((a, b) => b.mij - a.mij); organizeaza();
  dimensiune(); cam.position.set(400, 1700, 500); ctl.target.set(0, 1620, -20); panou(mobil.matches ? null : 'vederi'); vedere(0, true); zbor && (zbor.t = -1e4); requestAnimationFrame(cadru); dinHash();
  /* legătura pentru celelalte părți ale atlasului (histologie, fiziologie, farmacologie, patologie) */
  window.NeuroAtlas = {structuri: LISTA, dupaId: id => S.get(id), selecteaza: id => selecteaza(S.get(id) || null), izoleaza: (ids, nume) => izoleaza(ids ? new Set(ids) : null, nume || ''), vedere, intreguri: NOD, lant, arata: ids => { arata(ids.map(i => S.get(i))); dupaSchimbare(); }, ascunde: ids => ascunde(ids.map(i => S.get(i))), readuTot: () => readu(true), fisaIntreg: id => fisaNod(NOD.get(id)), stare: st, _: {R, scena, cam, ctl, sub, aduce, gata: () => !inLucru.size && !zbor}};
} catch (e) { console.error(e); $('incarca').hidden = false; $('incarca-t').textContent = 'Atlasul nu s-a încărcat. Reîncarcă pagina. Dacă ai deschis fișierul direct de pe disc, folosește adresa site-ului.'; }
