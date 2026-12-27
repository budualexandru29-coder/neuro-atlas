/* Unde se coboară când este atinsă o structură din model.
   Regula: primul nivel este țesutul structurii atinse, iar al doilea o celulă care chiar se găsește acolo. O disciplină fără o pagină potrivită locului nu apare.
   Valorile din `f`, pentru fiecare pagină: 0 = traseul paginii, care are deja țesutul acestui loc; 'J' = țesutul și celula locului, apoi sinapsa și receptorii paginii;
   o listă = țesutul și celula locului, apoi nivelurile din listă; {n} = exact nivelurile din n; 'P' = povestea întreagă a paginii, când structura face parte din ea. */
import { traseu, T, N, S, X, R, nig, str, raf } from './trasee.js';

const H = 'histologie/', F = 'fiziologie/', A = 'farmacologie/', M = 'morfopatologie/', B = 'fiziopatologie/';
const releu = [[0, 'Semnalele ajung la neuronii din acest nucleu'], [.5, 'Axonii lor duc rezultatul mai departe']];
const nuc = (p = {}) => T('nucleu', { neuron: 'proiectie', cul: '#9d86ff', spre: 'Axoni de proiecție', faze: releu, ...p });
const sange = p => nuc({ boala: 'hemoragie', faze: undefined, ...p });
const vasH = X('vas', { boala: 'hemoragie' }), vasT = X('vas', { boala: 'tromb' });
const alba = p => T('alba', p), axon = X('axon'), demiel = { n: [alba({ boala: 'demiel' }), X('glie', { boala: 'demiel' }), X('axon', { boala: 'demiel' }), X('membrana')] };
const fibra = { n: [alba(), X('glie'), axon, X('membrana')] }, nerv = { n: [T('nerv'), X('axon', { sistem: 'snp' }), X('membrana')] };
/* morfopatologia rămâne la țesutul bolnav; fiziopatologia coboară la mecanism: axonul fără mielină, vasul rupt sau astupat, sinapsa cu prea mult glutamat */
const conduc = { n: [alba({ boala: 'demiel' }), X('axon', { boala: 'demiel' }), X('membrana')] }, rupt = t => ({ n: [t, vasH] }), excito = [S('glutamat', { boala: 'excito' }), ...R('nmda-memantina')];
const placa = [S('acetilcolina', { placa: 1 }), ...R('nach-muscular')];
/* motoneuronii nervilor cranieni: nucleu, celulă, placa motorie */
const motor = (ochi) => ({ t: nuc({ neuron: 'motoneuron', cul: '#d98fb4', neuronNume: 'Motoneuron', spre: 'Axoni spre mușchi', lat: 1900 }), c: N('motoneuron'),
  f: { [H + 'neuron']: [placa[0]], ...(ochi ? { [F + 'ochi']: placa } : {}), [A + 'miorelaxante']: 'J', [B + 'miastenia']: [S('acetilcolina', { placa: 1, boala: 'miastenie' }), ...R('nach-muscular')] } });
const veget = f => ({ t: nuc({ neuron: 'vegetativ', cul: '#d4c05a', neuronNume: 'Neuron preganglionar', spre: 'Fibre preganglionare' }), c: N('vegetativ'), f: { [H + 'neuron']: [S('acetilcolina'), ...R('nach-nicotina')], ...f, [A + 'colinergic']: 'J' } });
const CORTEX = { t: T('cortex'), c: N('piramidal') };
const cortex = (fizio, f = {}) => ({ ...CORTEX, f: { [H + 'cortex']: 0, [H + 'piramidal']: 0, [H + 'sinapsa-em']: 0, ...fizio, [F + 'sinapsa']: 0, [F + 'integrare']: 0, [F + 'glutamat']: 0, [F + 'gaba']: 0, [F + 'electrotonic']: 0, [A + 'gabaergic']: 0, [A + 'antiepileptice']: { n: [T('cortex', { boala: 'epilepsie' }), N('piramidal', { boala: 'descarcari' }), 'J'] }, [A + 'anestezice-generale']: 0,
  [M + 'infarct']: 0, [M + 'neurodegenerare']: { n: [T('cortex'), N('piramidal', { boala: 'tau' }), S('glutamat', { boala: 'amiloid' }), ...R('gama-secretaza')] }, [M + 'tumori']: 0, ...f, [B + 'avc']: 0, [B + 'epilepsie']: 0, [B + 'excitotoxicitate']: 0, [B + 'tumori']: 0 } });

/* ---------- talamusul: toți nucleii au neuroni talamocorticali; diferă ce informație trece prin ei ---------- */
const TH = { neuronNume: 'Neuron talamocortical', cul: '#d98a5a', spre: 'Axoni spre scoarță', faze: [[0, 'Talamusul primește semnalul și îl filtrează'], [.5, 'Neuronii talamocorticali îl trimit la scoarță']] };
const talamus = (fizio, farma = {}, fp = {}) => ({ t: nuc(TH), c: N('proiectie'), f: { [H + 'neuron']: 'J', ...fizio, ...farma, [A + 'antiepileptice']: [S('glutamat'), ...R('cav3')], [A + 'anestezice-generale']: 'J', [M + 'hemoragie']: { n: [sange({ ...TH, faze: undefined })] }, ...fp, [B + 'avc-h']: rupt(sange({ ...TH, faze: undefined })), [B + 'epilepsie']: { n: [nuc(TH), N('proiectie', { boala: 'descarcari' }), S('glutamat'), ...R('cav3')] } } });
const glu = [S('glutamat'), ...R('ampa')], opi = [S('opioid'), ...R('mu')];
const durere = { [F + 'cai-durere']: glu };

/* ---------- nucleii bazali ---------- */
const striat = extra => ({ t: str(), c: N('spinos'), f: { [H + 'neuron']: [S('dopamina')], [F + 'nuclei-bazali']: 0, [A + 'antiparkinsoniene']: 0, [A + 'antipsihotice']: 0, [A + 'dopaminergic']: 'J', ...extra, [B + 'parkinson']: { n: [str(), N('spinos'), S('dopamina', { boala: 'denervare' }), ...R('d2')] } } });
const palid = { neuronNume: 'Neuron GABAergic', cul: '#8f9ad0', spre: 'Axoni inhibitori' }, subt = { neuronNume: 'Neuron glutamatergic', cul: '#e0a35a', spre: 'Axoni spre globul palid' };
const baz = p => ({ t: nuc(p), c: N('proiectie'), f: { [H + 'neuron']: [S('gaba')], [F + 'nuclei-bazali']: [S('gaba'), ...R('gabaa-diazepam')], [M + 'hemoragie']: { n: [sange({ ...p, faze: undefined })] }, [B + 'avc-h']: rupt(sange({ ...p, faze: undefined })) } });
const OSURI = { [M + 'mielom']: 0, [M + 'os-tumori']: 0, [M + 'osteomielita']: 0, [M + 'os-metabolic']: 0 };
const os = (f = {}, fara = []) => ({ t: T('os'), f: Object.fromEntries(Object.entries({ ...f, ...OSURI, [B + 'osteoarticular']: 0 }).filter(([k]) => !fara.includes(k))) });
const hipotalamus = f => ({ t: nuc({ neuron: 'vegetativ', cul: '#d98fb4', neuronNume: 'Neuron hipotalamic', spre: 'Axoni spre alte centre' }), c: N('vegetativ'), f: { [H + 'neuron']: [], ...f, [F + 'hipotalamus']: [S('glutamat')] } });
const punte = { neuronNume: 'Neuron de proiecție', cul: '#5a8fd0' };

/* de la particular la general; se folosește prima regulă care se potrivește cu id-ul (fără parte) sau cu grupul */
const REGULI = [
  /* scoarța */
  [/^(gyrus-precentralis|lobulus-paracentralis|sulcus-centralis|sulcus-precentralis.*)$/, cortex({ [F + 'motor']: 0 }, { [B + 'semne']: { n: [T('cortex', { neuron: 'piramidal-l5' }), N('piramidal-l5'), S('glutamat')] } })],
  [/^(gyrus-postcentralis|sulcus-postcentralis)$/, cortex({ [F + 'somatosenzorial']: glu, [F + 'cai-durere']: glu })],
  [/^gyri-temporales-transversi$|^sulcus-temporalis-transversus|^planum-temporale/, cortex({ [F + 'auz']: glu })],
  [/^gyrus-parahippocampalis$/, cortex({ [F + 'memorie']: 'J' }, { [A + 'antialzheimer']: 'J' })],
  ['cxo', cortex({ [F + 'v1']: 0, [F + 'percepție']: 0, [F + 'cai-vizuale']: 0 })],
  [['cxf', 'cxp', 'cxt', 'cxi', 'cxl'], cortex({}, {})],
  ['hp', { t: T('hipocamp'), c: N('ca1'), f: { [H + 'hipocamp']: 0, [F + 'memorie']: 0, [F + 'ltp']: 0, [A + 'antialzheimer']: 0, [A + 'benzodiazepine']: 0, [A + 'antiepileptice']: 0, [M + 'neurodegenerare']: 0, [B + 'epilepsie']: { n: [T('hipocamp', { boala: 'epilepsie' }), N('ca1', { boala: 'descarcari' }), 'J'] } } }],
  ['am', { t: nuc({ neuron: 'piramidal', neuronNume: 'Neuron principal', cul: '#c08ad0' }), c: N('piramidal'), f: { [H + 'neuron']: 'J', [F + 'memorie']: 'J', [F + 'ltp']: 'J', [A + 'benzodiazepine']: 'J', [B + 'epilepsie']: { n: [nuc({ neuron: 'piramidal', neuronNume: 'Neuron principal', cul: '#c08ad0' }), N('piramidal', { boala: 'descarcari' }), 'J'] } } }],
  /* mușchii ochiului: miastenia începe adesea aici */
  [/^musculus-/, { t: T('muschi'), f: { [H + 'placa']: 0, [F + 'toxine']: { n: [T('muschi'), 'J'] }, [A + 'miorelaxante']: { n: [T('muschi'), 'J'] }, [B + 'miastenia']: 0 } }], [/^(anulus-tendineus|discus-intervertebralis)/, { f: {} }],
  /* talamus */
  [/^lamina-medullaris/, { t: alba(), f: { [H + 'glia']: 0, [F + 'fibre']: fibra, [M + 'sm']: demiel } }],
  [/^nucleus-reticularis-thalami$/, { t: nuc({ neuronNume: 'Neuron GABAergic', cul: '#8f9ad0', spre: 'Axoni spre nucleii talamici' }), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'somn']: [S('gaba')], [A + 'antiepileptice']: [S('gaba'), ...R('cav3')], [M + 'hemoragie']: { n: [sange({ neuronNume: 'Neuron GABAergic', cul: '#8f9ad0', spre: 'Axoni spre nucleii talamici' })] }, [B + 'epilepsie']: { n: [nuc({ neuronNume: 'Neuron GABAergic', cul: '#8f9ad0', spre: 'Axoni spre nucleii talamici' }), N('proiectie', { boala: 'descarcari' }), S('gaba'), ...R('cav3')] } } }],
  [/^nucleus-ventralis-postero(lateralis|medialis)/, talamus({ [F + 'somatosenzorial']: glu, ...durere }, { [A + 'opioide']: 'J' }, { [B + 'durere']: opi })],
  [/^corpus-geniculatum-laterale/, talamus({ [F + 'cai-vizuale']: glu })], [/^corpus-geniculatum-mediale/, talamus({ [F + 'auz']: glu })],
  [/^nucleus-ventralis-(anterior|lateralis)/, talamus({ [F + 'nuclei-bazali']: glu, [F + 'cerebel']: glu, [F + 'motor']: glu })],
  [/^nucleus-(centralis|centromedianus|parafascicularis)/, talamus({ [F + 'somn']: glu, ...durere }, { [A + 'opioide']: 'J' }, { [B + 'durere']: opi })],
  [/^nucleus-(pulvinaris|lateralis-posterior|limitans)/, talamus({ [F + 'percepție']: glu })],
  [/^thalamus$/, talamus({ [F + 'somatosenzorial']: glu, ...durere, [F + 'somn']: glu }, { [A + 'opioide']: 'J' }, { [B + 'durere']: opi })],
  ['th', talamus({ [F + 'memorie']: glu })],
  /* nucleii bazali și prozencefalul bazal */
  [/^pontes-grisei/, striat({})], [/^putamen$/, striat({ [M + 'hemoragie']: 0, [B + 'avc-h']: 0 })], [/^nucleus-caudatus$/, striat({ [M + 'hemoragie']: { n: [sange({ cul: '#7fb2e8', neuron: 'spinos', neuronNume: 'Neuron spinos mediu' })] } })], [/^nucleus-accumbens$/, striat({ [A + 'excitante']: 'J' })],
  [/^globus-pallidus/, baz(palid)], [/^nucleus-subthalamicus/, { ...baz(subt), f: { [H + 'neuron']: [S('glutamat')], [F + 'nuclei-bazali']: glu } }],
  [/^(nuclei-cholinergici|stria-diagonalis|nuclei-septales)/, { t: nuc({ cul: '#a586ff', neuronNume: 'Neuron colinergic', spre: 'Axoni spre cortex' }), c: N('proiectie'), f: { [H + 'neuron']: [S('acetilcolina')], [F + 'memorie']: [S('acetilcolina'), ...R('m1')], [A + 'colinergic']: 0, [A + 'antialzheimer']: 'J' } }],
  ['bg', { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'integrare']: 'J' } }],
  /* hipotalamus, hipofiză, epitalamus */
  [/^(nucleus-suprachiasmaticus|area-hypothalamica-lateralis|nucleus-tuberomammillaris)$/, hipotalamus({ [F + 'somn']: 'J' })],
  [/^nucleus-(supraopticus|paraventricularis)/, { t: nuc({ neuron: 'vegetativ', cul: '#d98fb4', spre: 'Axoni spre neurohipofiză', neuronNume: 'Neuron neurosecretor' }), c: N('vegetativ'), f: { [H + 'neuron']: [], [F + 'hipotalamus']: 0 } }],
  [/hypophysis$/, { f: { [F + 'hipotalamus']: 'P' } }], [/^glandula-pinealis$/, { f: {} }], [/^hypothalamus$/, hipotalamus({ [F + 'somn']: 'J' })], ['hy', hipotalamus({})],
  [/^(habenula|zona-incerta|lamina-terminalis)$/, { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'integrare']: 'J' } }], [/^(stria-medullaris|campi-perizonales)/, { t: alba(), f: { [H + 'glia']: 0, [F + 'fibre']: fibra, [M + 'sm']: demiel } }],
  /* trunchiul */
  [/^substantia-nigra$/, { t: nig(), c: N('dopaminergic'), f: { [H + 'neuron']: [S('dopamina')], [F + 'nuclei-bazali']: { n: [nig(), N('dopaminergic'), S('dopamina'), ...R('d1')] }, [A + 'dopaminergic']: 0, [A + 'antiparkinsoniene']: { n: [nig({ boala: 'lewy' }), N('dopaminergic', { boala: 'lewy' }), 'J'] }, [M + 'neurodegenerare']: { n: [nig({ boala: 'lewy' }), N('dopaminergic', { boala: 'lewy' }), S('dopamina', { boala: 'denervare' })] }, [B + 'parkinson']: 0 } }],
  [/^area-tegmentalis-ventralis$/, { t: nig({ spre: 'Axoni spre nucleul accumbens', faze: releu }), c: N('dopaminergic'), f: { [H + 'neuron']: [S('dopamina')], [A + 'dopaminergic']: 'J', [A + 'excitante']: 'J', [A + 'antipsihotice']: 'J' } }],
  [/^nucleus-raphes/, { t: raf(), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'somn']: [S('serotonina')], [F + 'analgezie']: [S('serotonina')], [A + 'serotoninergic']: 0, [A + 'antidepresive']: 0 } }],
  [/^substantia-grisea-(centralis|periventricularis)$/, { t: nuc({ cul: '#c98a7a', spre: 'Axoni spre nucleii rafeului' }), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'analgezie']: 'J', [A + 'opioide']: 'J' } }],
  [/^colliculus-superior$/, { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'cai-vizuale']: glu } }], [/^colliculus-inferior$/, { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'auz']: glu } }],
  [/^nucleus-ruber$/, { t: nuc({ cul: '#d97a6a' }), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'cerebel']: glu, [F + 'motor']: glu } }], [/^nucleus-tegmentalis-(pedunculopontinus|laterodorsalis)$/, { t: nuc({ neuronNume: 'Neuron colinergic' }), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'somn']: [S('acetilcolina')], [A + 'colinergic']: 'J' } }],
  [/^area-pretectalis$/, { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'pupilar']: glu } }], [/^nucleus-olivaris-inferior$|^oliva$/, { t: nuc({ spre: 'Fibre agățătoare spre cerebel' }), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'cerebel']: glu } }],
  [/^(pyramis-medullae-oblongatae|decussatio-pyramidum|basis-pedunculi)$/, { t: alba(), f: { [H + 'glia']: 0, [F + 'motor']: fibra, [M + 'sm']: demiel, [B + 'semne']: conduc } }],
  [/^nuclei-pontis$/, { t: nuc({ ...punte, spre: 'Fibre spre cerebel' }), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'cerebel']: glu, [F + 'motor']: glu } }], [/^nuclei-parabrachiales$/, { t: nuc(punte), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'gust-miros']: glu, [F + 'cai-durere']: glu } }],
  [/^formatio-reticularis/, { t: nuc(punte), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'somn']: [S('glutamat')], [A + 'barbiturice']: 'J' } }],
  [/^locus-coeruleus$/, { t: nuc({ neuronNume: 'Neuron noradrenergic', cul: '#5a8fd0', spre: 'Axoni noradrenergici' }), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'somn']: [S('noradrenalina')], [A + 'adrenergic']: 0, [A + 'antidepresive']: [S('noradrenalina', { med: { nume: 'Nortriptilină', tinta: 'transportor' } }), ...R('dat-nortriptilina')] } }],
  [/^(nucleus-(gracilis|cuneatus)|tuberculum-(gracile|cuneatum))$/, { t: nuc({ cul: '#5fb0d0', spre: 'Lemniscul medial, spre talamus' }), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'somatosenzorial']: glu } }], [/^nucleus-olivaris-superior$/, { t: nuc({ spre: 'Axoni spre coliculul inferior' }), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'auz']: glu } }],
  [/^pons$/, { t: nuc(punte), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'somn']: [S('noradrenalina')], [A + 'adrenergic']: 0, [A + 'barbiturice']: 'J', [M + 'hemoragie']: { n: [sange(punte)] }, [B + 'avc-h']: rupt(sange(punte)) } }],
  [/^(mesencephalon|medulla-oblongata)$/, { t: nuc(punte), c: N('proiectie'), f: { [H + 'neuron']: [], [F + 'somn']: [S('glutamat')], [A + 'barbiturice']: 'J' } }],
  [/^(nucleus-nervi-(oculomotorii|trochlearis|abducentis)|colliculus-facialis)$/, motor(1)], [/^(trigonum-nervi-hypoglossi|nucleus-nervi-|nucleus-ambiguus|nucleus-motorius-nervi-trigemini)/, motor(0)],
  [/^nucleus-accessorius-nervi-oculomotorii$/, veget({ [F + 'pupilar']: 0 })], [/^(nucleus-(salivatorius|dorsalis-nervi-vagi)|trigonum-nervi-vagi)/, veget({})],
  [/^(nuclei-sensorii-nervi-trigemini|tuberculum-trigeminale)$/, { t: nuc({ spre: 'Axoni spre talamus (VPM)' }), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'somatosenzorial']: glu, [F + 'cai-durere']: glu } }],
  [/^(nuclei-vestibulares|area-vestibularis)$/, { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'vestibular']: glu } }], [/^nucleus-cochlearis/, { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'auz']: glu } }], [/^nucleus-tractus-solitarii$/, { t: nuc(), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'gust-miros']: glu } }],
  /* cerebel */
  ['cbl', { t: T('cerebel'), c: N('purkinje'), f: { [H + 'cerebel']: 0, [F + 'cerebel']: 0, [A + 'gabaergic']: 'J' } }],
  ['cbn', { t: nuc({ cul: '#58c0b0', spre: 'Axoni spre talamus și trunchi' }), c: N('proiectie'), f: { [H + 'neuron']: 'J', [F + 'cerebel']: 'J', [M + 'hemoragie']: { n: [sange({ cul: '#58c0b0' })] }, [B + 'avc-h']: rupt(sange({ cul: '#58c0b0' })) } }],
  /* substanța albă: diferă ce fel de informație duce tractul */
  ...[[/^capsula-interna-crus-anterius/, {}], [/^capsula-interna-crus-posterius|^corona-radiata-superior/, { [F + 'motor']: fibra, [F + 'somatosenzorial']: fibra }, { [B + 'semne']: conduc }], [/^capsula-interna-pars-retro/, { [F + 'cai-vizuale']: fibra, [F + 'auz']: fibra }], [/^stratum-sagittale/, { [F + 'cai-vizuale']: fibra }],
    [/^(capsula-interna|tractus-cortico)/, { [F + 'motor']: fibra }, { [B + 'semne']: conduc }], [/^radiatio-optica/, { [F + 'cai-vizuale']: fibra }], [/^radiatio-acustica/, { [F + 'auz']: fibra }], [/^(lemniscus-medialis|radiatio-thalami-superior|fasciculus-(gracilis|cuneatus))/, { [F + 'somatosenzorial']: fibra }], [/^(lemniscus-spinalis|tractus-posterolateralis)/, { [F + 'cai-durere']: fibra }],
    [/^(fibrae-corticostriatae|ansa-|fasciculus-lenticularis|fasciculus-subthalamicus)/, { [F + 'nuclei-bazali']: fibra }], [/^(fornix|columna-fornicis|fibrae-fornicis|cingulum|alveus|tractus-mammillothalamicus|commissura-fornicis)/, { [F + 'memorie']: fibra }], [/^(pedunculus-cerebellaris|tractus-dentato|tractus-spinocerebellaris|tractus-.*pontinus|fibrae-.*cerebell|corpus-medullare)/, { [F + 'cerebel']: fibra }], [['wm', 'wp', 'wa', 'wc', 'wk', 'mw'], {}]]
    .map(([k, f, b = {}]) => [k, { t: alba(), f: { [H + 'glia']: 0, ...f, [F + 'fibre']: fibra, [M + 'sm']: demiel, ...b }, doar: k.source ? ['wm', 'wp', 'wa', 'wc', 'wk', 'mw'] : null }]),
  /* măduva */
  [/^cornu-anterius/, { t: T('maduva'), c: N('motoneuron'), f: { [H + 'medulara']: 0, [F + 'reflexe']: 0, [F + 'motor']: placa, [A + 'miorelaxante']: 0, [B + 'semne']: { n: [T('maduva', { boala: 'leziune' }), N('motoneuron')] } } }],
  [/^(cornu-posterius|nucleus-proprius)/, { t: T('maduva', { durere: 1, neuron: 'proiectie', neuronNume: 'Neuron spinotalamic' }), c: N('proiectie'), f: { [H + 'medulara']: { n: [T('maduva', { durere: 1, neuron: 'proiectie', neuronNume: 'Neuron spinotalamic' }), N('proiectie'), S('opioid')] }, [F + 'cai-durere']: 0, [F + 'analgezie']: 0, [F + 'durere-viscerala']: 0, [A + 'opioide']: 0, [B + 'durere']: opi } }],
  [/^nucleus-intermedio/, veget({ [H + 'neuron']: [S('acetilcolina'), ...R('nach-nicotina')] })],
  [['ms', 'mg'], { t: T('maduva'), c: N('motoneuron'), f: { [H + 'medulara']: 0, [F + 'reflexe']: 0, [F + 'cai-durere']: 0, [F + 'analgezie']: 0, [A + 'miorelaxante']: 0, [A + 'opioide']: 0, [M + 'sm']: demiel, [B + 'semne']: { n: [T('maduva', { boala: 'leziune' }), N('motoneuron')] }, [B + 'durere']: { n: [T('maduva', { durere: 1, neuron: 'proiectie', neuronNume: 'Neuron spinotalamic' }), N('proiectie'), ...opi] } } }],
  /* nervii */
  [/^nervus-bulbus-et/, { f: { [F + 'gust-miros']: 0 } }], [/^(nervus-opticus|tractus-opticus|chiasma-opticum)/, { t: alba(), f: { [H + 'glia']: 0, [F + 'cai-vizuale']: fibra, [M + 'sm']: demiel, [B + 'analizatori']: conduc } }],
  [/^nervus-(vestibulocochlearis|cochlearis)/, { t: T('nerv'), f: { [H + 'nerv']: 0, [F + 'transducție-auz']: 'P', [B + 'analizatori']: 'P' } }], [/^nervus-vestibularis/, { t: T('nerv'), f: { [H + 'nerv']: 0, [F + 'vestibular']: 'P' } }],
  [/^ganglia-spinalia$/, { t: T('nucleu', { nume: 'Ganglionul spinal', neuron: 'pseudounipolar', cul: '#d98fb4', satelite: 1, spre: 'Fibre spre măduvă și periferie', lat: 900 }), c: N('pseudounipolar'), f: { [H + 'ganglion-spinal']: 0, [F + 'nociceptie']: [X('membrana'), ...R('trpv1')], [B + 'durere']: [X('membrana'), ...R('cgrp')] } }],
  ['sy', { t: T('nucleu', { nume: 'Ganglionul vegetativ', neuron: 'vegetativ', cul: '#c08ad0', satelite: 1, spre: 'Fibre postganglionare' }), c: N('vegetativ'), f: { [H + 'ganglion-veg']: 0, [A + 'adrenergic']: 'J', [A + 'colinergic']: [S('acetilcolina'), ...R('nach-nicotina')] } }],
  /* nervii senzitivi și ramurile cutanate nu ajung la mușchi */
  [/^(nervus-(occipitalis-minor|auricularis-magnus|transversus-colli|ophthalmicus|maxillaris|buccalis|lingualis|mentalis|saphenus|suralis|cutaneus-.*)|nervi-supraclaviculares|radi(x-sensoria-nervi-trigemini|ces-posteriores-nervorum-spinalium|x-(anterior|posterior)-nervi-cutanei-.*)|ramus-(meningeus-nervi-maxillaris|superficialis-nervi-radialis|dorsalis-nervi-ulnaris|palmaris-nervi-(ulnaris|mediani)|communicans-nervi-mediani-cum-nervo-ulnari|femoralis-nervi-genitofemoralis|infrapatellaris-.*|communicans-suralis-.*|(anterior|posterior)-nervi-cutanei-.*)|rami-(cutanei-.*|digitales-dorsales-.*|digitales-palmares-communes-nervi-ulnaris|digitales-(palmares|plantares)-proprii-.*))$/, { t: T('nerv'), f: { [H + 'nerv']: 0, [F + 'nociceptie']: 0, [F + 'pa']: 0, [F + 'fibre']: 0, [F + 'repaus']: 0, [A + 'anestezice-locale']: 0, [B + 'snp']: 0 } }],
  /* coarda timpanului duce gustul și fibre parasimpatice */
  [/^chorda-tympani$/, { t: T('nerv'), f: { [H + 'nerv']: 0, [F + 'gust-miros']: 'P', [F + 'pa']: 0, [F + 'fibre']: 0, [F + 'repaus']: 0, [A + 'anestezice-locale']: 0, [B + 'snp']: 0 } }],
  /* rădăcinile motorii și nervii cranieni motori nu sunt căi ale durerii */
  [/^(radix-motoria-nervi-trigemini|radices-anteriores-nervorum-spinalium|nervus-(oculomotorius-iii|trochlearis-iv|abducens-vi|accessorius-xi|hypoglossus-xii))$/, { t: T('nerv'), f: { [H + 'nerv']: 0, [H + 'placa']: { n: [T('nerv'), ...placa] }, [F + 'pa']: 0, [F + 'fibre']: 0, [F + 'repaus']: 0, [A + 'anestezice-locale']: 0, [B + 'snp']: 0 } }],
  [['nc', 'pc', 'pb', 'pi', 'pl', 'ps', 'pr'], { t: T('nerv'), f: { [H + 'nerv']: 0, [H + 'placa']: { n: [T('nerv'), ...placa] }, [F + 'pa']: 0, [F + 'fibre']: 0, [F + 'repaus']: 0, [F + 'nociceptie']: 0, [A + 'anestezice-locale']: 0, [B + 'snp']: 0 } }],
  /* vase, ventriculi, meninge */
  [/^arteria-meningea-media$/, { f: { [M + 'trauma']: 0 } }], [/^(arcus-aortae|truncus-brachiocephalicus|arteria-subclavia|arteria-carotis-(communis|externa)|arteria-ophthalmica)/, { f: {} }],
  /* paginile despre AVC vorbesc numai despre creier */
  [/^arteria-spinalis/, { t: X('vas'), f: { [H + 'bhe']: { n: [X('glie'), X('vas')] }, [F + 'bhe']: { n: [X('vas'), 'J'] }, [F + 'fsc']: { n: [X('vas')] } } }],
  ['ar', { t: X('vas'), f: { [H + 'bhe']: { n: [X('glie'), X('vas')] }, [F + 'bhe']: { n: [X('vas'), 'J'] }, [F + 'fsc']: { n: [X('vas')] }, [M + 'infarct']: { n: [vasT] }, [M + 'hemoragie']: { n: [vasH] }, [B + 'avc']: { n: [vasT, ...excito] }, [B + 'avc-h']: { n: [X('vas', { boala: 'edem' }), ...R('aqp4')] } } }],
  [/^sinus-sagittalis-superior$/, { f: { [M + 'trauma']: 0 } }], [/^(falx|tentorium)/, { f: { [M + 'trauma']: 0, [M + 'infectii']: 0 } }],
  ['ve', { t: T('ventricul'), f: { [H + 'bhe']: 0, [F + 'lcr']: 0, [F + 'pic']: 0, [M + 'edem']: 0, [B + 'hidrocefalie']: 0, [B + 'hic']: 0, [B + 'circulatie']: 0 } }],
  [/^area-postrema$/, { t: X('vas'), f: { [F + 'bhe']: { n: [X('vas'), 'J'] }, [H + 'bhe']: { n: [X('glie'), X('vas')] } } }],
  /* simțuri */
  [/^retina$/, { t: T('retina'), c: X('senzor', { tip: 'baston' }), f: { [H + 'retina']: 0, [F + 'fototransducție']: 0, [F + 'camp-receptor']: 0 } }], [/^iris$/, { f: { [F + 'pupilar']: 'P', [F + 'ochi']: 'P' } }], [/^(cornea|lens|corpus-vitreum)$/, { f: { [F + 'ochi']: 'P' } }],
  [/^cochlea$/, { t: T('corti'), c: X('senzor', { tip: 'paroasa' }), f: { [H + 'corti']: 0, [F + 'transducție-auz']: 0, [F + 'auz']: 0, [B + 'analizatori']: 0 } }], [/^vestibulum/, { f: { [F + 'vestibular']: 0 } }], [/^(membrana-tympanica|malleus|incus|stapes)$/, { f: { [F + 'auz']: 'P' } }],
  /* oase */
  [/^ossa-pedis$/, os({ [M + 'guta']: 0 })], ['sk', os({ [M + 'paget']: 0 }, [B + 'osteoarticular'])], [['sv', 'so'], os()],
];
const scurt = id => id.replace(/-[sd]$/, '');
const regula = s => { const id = scurt(s.id); return REGULI.find(([k, r]) => (k.test ? k.test(id) : [].concat(k).includes(s.g)) && (!r.doar || r.doar.includes(s.g)))?.[1]; };

/* un întreg virtual (lobul, mezencefalul, ochiul) fără regulă proprie o ia pe a părții care îl reprezintă */
const potrivita = s => regula(s) || (s.virt ? regula(s.fata) : undefined);

/* paginile care se pot deschide din structură, în ordinea importanței; întregul le adaugă la sfârșit pe cele ale părților lui */
export const pagini = s => [...new Set([s, ...(s.virt ? s.parti : [])].flatMap(x => Object.keys(potrivita(x)?.f || {})))];
const NUMESC = new Set(['nucleu']);
/* traseul unei pagini, pornit din structura atinsă */
export function traseuLoc(id, s) {
  /* pagina care ține de o singură parte a întregului coboară în acea parte */
  if (s?.virt && !(id in (potrivita(s)?.f || {}))) s = s.parti.find(x => id in (potrivita(x)?.f || {})) || s;
  const P = traseu(id), r = s && potrivita(s), v = r?.f[id]; if (!P || v === undefined || v === 'P') return P;
  const jos = P.niveluri.filter(x => ['sinapsa', 'receptor', 'sit'].includes(x[0])); let niv, var_ = null;
  if (v === 0) { niv = P.niveluri; var_ = P.variante; } else { niv = v === 'J' ? [r.t, r.c, 'J'] : Array.isArray(v) ? [r.t, r.c, ...v] : v.n; if (niv.includes('J')) var_ = P.variante; niv = niv.flatMap(x => x === 'J' ? jos : [x]).filter(Boolean); }
  /* nucleul poartă numele structurii atinse */
  if (v !== 0) niv = niv.map((x, i) => i === 0 && x[0] === 'tesut' && NUMESC.has(x[1].tip) && !x[1].satelite ? ['tesut', { ...x[1], nume: s.ro.replace(/ \(.*\)$/, '') }] : x);
  /* povestea pe stadii rămâne dacă structura este una dintre cele atinse de boală */
  const k = scurt(s.id), et = P.anat.etape, inPoveste = et?.some(e => e.ids.includes(k) || e.ids.includes(s.id));
  const anat = inPoveste ? { ...P.anat, tinta: s.id } : { ids: s.ln || s.m?.isLine ? [] : [s.id], trac: s.ln || s.m?.isLine ? [s.id] : [], tcul: P.anat.tcul, tinta: s.id, cul: P.anat.cul || '#ffb454', text: `${s.ro}. Coborâm în țesutul de aici.`, nume: s.ro };
  return { ...P, anat, niveluri: niv, variante: var_ };
}
/* Fiecare disciplină are etajul ei: histologia și morfopatologia țesutul, fiziologia semnalul, farmacologia molecula, fiziopatologia mecanismul.
   La schimbarea disciplinei se intră direct la nivelul ei care arată altceva decât era pe ecran; dacă nivelul curent are o versiune proprie, se rămâne la el. */
const ETAJ = { histologie: ['tesut', 'glie', 'neuron'], fiziologie: ['sinapsa', 'membrana', 'senzor', 'vas'], farmacologie: ['sinapsa', 'membrana', 'receptor'], morfopatologie: ['tesut', 'vas'], fiziopatologie: ['sinapsa', 'vas', 'axon', 'neuron', 'membrana'] };
export function intrare(id, niveluri, vechi, tip) {
  const v = new Set(vechi.map(x => JSON.stringify(x))), acum = JSON.stringify(vechi.find(x => x[0] === tip)), E = ETAJ[id.split('/')[0]] || []; let b = 0, bs = -1;
  niveluri.forEach((x, i) => { const nou = !v.has(JSON.stringify(x)), e = E.indexOf(x[0]), s = (nou ? 10 : JSON.stringify(x) !== acum ? 5 : 0) + (nou && e >= 0 && x[0] === tip ? 6 : 0) + (e < 0 ? -8 : 4 - e * .5) - i * .01; if (s > bs) { bs = s; b = i; } });
  return b;
}
