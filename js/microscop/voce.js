/* Naratorul simulatoarelor. Textul rostit al fiecărui pas stă în date/voce/texte.json, iar înregistrările Gemini în date/voce/<id>.mp3,
   făcute dinainte de construire/voci/genereaza.py; site-ul nu conține nicio cheie. Un pas fără înregistrare este citit de vocea românească a dispozitivului, dacă există. */
const BAZA = new URL('../../date/voce/', import.meta.url).href, CHEIE = 'na-voce';
let texte = null, durate = {}, incarc = null, sunet = null, acum = null;
let pornita = (() => { try { return localStorage.getItem(CHEIE) === '1'; } catch { return false; } })();

const ia = f => fetch(BAZA + f, { cache: 'no-cache' }).then(r => r.ok ? r.json() : {}).catch(() => ({}));
const aduce = () => incarc ||= Promise.all([ia('texte.json'), ia('index.json')]).then(([t, i]) => { texte = t; durate = i; });
const locala = () => window.speechSynthesis?.getVoices().find(v => /^ro\b/i.test(v.lang));
window.speechSynthesis?.getVoices();
if (pornita) aduce();

/* pasul deschis dintr-o structură poartă numele ei; se rostește partea comună, numele stă pe ecran */
const cauta = t => texte?.[t] || texte?.[t.match(/Coborâm în țesutul de aici\.$/)?.[0]] || (/: neuronii descarcă ritmic$/.test(t) && texte?.['Neuronii descarcă ritmic']) || null;
export const activa = () => pornita;
/* o voce există dacă pasul este înregistrat sau dacă dispozitivul știe românește */
export async function comuta() {
  pornita = !pornita; try { localStorage.setItem(CHEIE, pornita ? '1' : '0'); } catch {}
  if (!pornita) { taci(); return ''; }
  sunet ||= new Audio(); await aduce(); if (Object.keys(durate).length || locala()) return ''; await new Promise(r => setTimeout(r, 400)); if (locala()) return '';
  pornita = false; return 'Dispozitivul nu are o voce în română.';
}
export function taci() { acum = null; if (sunet) { sunet.onended = sunet.onerror = null; sunet.pause(); } window.speechSynthesis?.cancel(); }
export const vorbeste = () => !!acum;
export function pauza(p) { if (!acum) return; if (acum.tip === 'fisier') p ? sunet.pause() : sunet.play().catch(() => {}); else p ? speechSynthesis.pause() : speechSynthesis.resume(); }
/* cât durează rostirea, în secunde, la viteza normală */
export const durata = t => { const x = cauta(t); return x && durate[x[0]] || (x ? x[1].length : t.length) / 13.5; };

export function spune(t, viteza = 1) {
  taci(); if (!pornita || !t) return; if (!texte) { aduce().then(() => { if (pornita && acum === eu) { acum = null; spune(t, viteza); } }); const eu = acum = { tip: 'asteapta' }; return; }
  const [id, rostit] = cauta(t) || [null, t], v = Math.min(1.5, Math.max(.8, viteza)), eu = acum = { tip: 'fisier' }, gata = () => { if (acum === eu) acum = null; };
  const local = () => { if (acum !== eu) return; const g = locala(); if (!g) return gata(); eu.tip = 'local'; const u = new SpeechSynthesisUtterance(rostit); u.voice = g; u.lang = g.lang; u.rate = .95 * v; u.onend = u.onerror = gata; eu.u = u; speechSynthesis.speak(u); /* unele telefoane nu anunță sfârșitul */ setTimeout(gata, rostit.length / 9 / v * 1000 + 4000); };
  if (!id || !durate[id]) return Object.keys(durate).length > 200 ? gata() : local(); /* două voci amestecate ar deruta */
  sunet ||= new Audio(); sunet.src = `${BAZA}${id}.mp3?v=${durate[id]}`; /* o replică reînregistrată are altă durată, deci nu vine cea veche din memoria browserului */ sunet.preservesPitch = true; sunet.playbackRate = v; sunet.onended = gata; sunet.onerror = local; sunet.play().catch(e => { if (e.name !== 'AbortError') gata(); });
}
