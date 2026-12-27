# Atlas 3D al sistemului nervos

Model anatomic 3D interactiv al sistemului nervos uman, în română și latină. Rulează direct în browser, pe laptop și pe telefon. Scoarța, cerebelul și secțiunile vin dintr-un creier uman real, scanat la 0,1 mm. Conține 1246 de structuri: cortex, nuclei, căi, trunchi, cerebel, ventriculi, măduvă, meninge, nervi cranieni și spinali, vase, coloana vertebrală, mușchii ochiului.

Este fundația anatomică a proiectului. Histologia, fiziologia, farmacologia și patologia se vor lega de structurile de aici prin identificatorii lor.

Este un instrument de studiu, nu unul de diagnostic.

## Publicare ca site

1. Deschide **Settings → Pages** în acest repository.
2. La **Source** alege **Deploy from a branch**.
3. La **Branch** alege **main** și **/ (root)**, apoi **Save**.

După un minut sau două, atlasul apare la `https://budualexandru29-coder.github.io/neuro-atlas/`. Orice modificare din `main` se publică apoi singură. Nu există pas de compilare.

Pentru a-l deschide local este nevoie de un server mic, fiindcă browserul nu încarcă datele din `file://`:

```
python3 -m http.server 8000
```

apoi `http://localhost:8000`.

## Legături către o structură

Adaugă identificatorul după `#`, de exemplu `…/neuro-atlas/#nucleus-caudatus-s`. Sufixul `-s` înseamnă stânga, `-d` dreapta, `-v` vermis. Identificatorii vin din numele latin și trebuie să rămână neschimbați, fiindcă alte module se leagă de ei. Îi vezi în fișa fiecărei structuri și în `data/atlas.json`.

## Folosire din alte module

```js
NeuroAtlas.structuri                    // lista completă
NeuroAtlas.dupaId('nucleus-ruber-s')    // o structură
NeuroAtlas.selecteaza('nucleus-ruber-s')
NeuroAtlas.izoleaza(['nucleus-ruber-s', 'nucleus-ruber-d'], 'nucleii roșii')
NeuroAtlas.izoleaza(null)               // arată tot
NeuroAtlas.vedere(3)                    // vederile predefinite, de la 0
NeuroAtlas.intreguri.get('cerebel')     // un întreg: nume, copii (subîntreguri), ale (structuri directe), toate (toate structurile)
NeuroAtlas.lant('cerebel-s')            // drumul de sus în jos: Encefal, Cerebel, Emisfera cerebeloasă stângă
NeuroAtlas.fisaIntreg('cerebel')        // deschide fișa întregului
NeuroAtlas.ascunde(['pons'])            // ascunde structuri, cu posibilitate de revenire
NeuroAtlas.readuTot()                   // readuce tot ce a fost ascuns
```

## Întregurile

Fiecare structură aparține unui întreg. `meta.arbore` din `atlas.json` conține arborele (`id`, `nume`, `p` = părintele, `o` = 1 dacă nivelul este un organ sau o parte mare, oferită la „Ascunde tot”), iar câmpul `in` al structurii spune din care face parte. De exemplu lobulul VI stâng are `in: cerebel-s`, care face parte din `cerebel`, care face parte din `encefal`.

## Stilul interfeței

Culorile, fonturile și dimensiunile comune sunt variabile CSS la începutul fișierului `css/atlas.css` (`--fond`, `--pan`, `--lin`, `--acc` violet, `--cy` cyan, `--avert`, `--f-date` JetBrains Mono, `--f-text` IBM Plex Sans). Piesele refolosibile sunt clasele `.seg` (butoane grupate), `.com` (comutator), `.cap` (rând de strat), `.bara`, `.butoane`, `.drum`, plus fișa `#fisa` și panourile din `#panou`.

## Ambientul

`js/ambient.js` pornește muzica și mișcă galaxia, iar `js/galaxie.js` o desenează pe o pânză separată, în spatele modelului (pânza `#scena` este transparentă). `date/ambient/partitura.json` conține intensitatea fiecărui strat al muzicii, de 10 ori pe secundă, și momentul fiecărui clopot; imaginea le citește la timpul redat, deci rămâne sincronă. Basul luminează miezul, armonia aprinde și rotește brațele, corul umple ceața din jur, vântul mișcă gazul, fiecare clopot aprinde o stea, iar fiecare schimbare de acord trimite un val din centru.

Muzica pornește la prima atingere, scade cât vorbește naratorul și se oprește când pagina nu este vizibilă. Din alte module: `NeuroAmbient.porneste()`, `NeuroAmbient.opreste()`, `NeuroAmbient.stare()`. Refacerea sunetului: `python3 construire/ambient/compune.py /tmp/lucru date/ambient` (numpy, scipy, pyloudnorm, ffmpeg).

## Ce este în fiecare folder

| Folder | Conținut |
|---|---|
| `index.html`, `css/`, `js/` | vizualizatorul |
| `vendor/` | three.js 0.186.1 (MIT) |
| `data/atlas.json` | catalogul structurilor |
| `data/*.bin` | geometria, IRM-ul și etichetele |
| `construire/` | scripturile Python care au produs datele din surse |

Scripturile din `construire/` au căile scrise pentru mașina pe care au rulat și cer descărcarea separată a surselor. Sunt păstrate ca să se vadă exact cum a fost obținută fiecare formă. Creierul ex vivo, în ordine: `ex_conv`, `ex_seg`, `ex_ter`, `ex_seg2`, `ex_norm`, `ex_norm2` (corectarea luminozității inegale a scanării), `ex_pial` A, `ex_alba` (scoate insulele false de scoarță din centrul oval), `ex_pial` B (scoarța și șanțurile), `ex_mesh3` L și R (suprafața netedă), `ex_lab` L și R, `ex_cx`, `ex_bs`, `ex_fix`, `ex_suit`, `ex_cbl`, `ex_cbl2` (nucleul dințat), `ex_cbl3` A, C, W2, S, M și `ex_cbl4` (cerebelul cu folii), `ex_sub`, `ex_allen`, apoi `neu0`, `b_hip` (hipotalamusul), `pack`, `vols2`, iar pentru secțiuni `hd_conv`, `hd_baza`, `hd_scrie` și `m_sect`. `rnd`, `vz` și `vc` desenează imagini de verificare.

Corectarea suprafețelor se face după construcția de bază, iar `pack` aplică rezultatele (`rep_*.pkl`) fără să schimbe ID-urile. Ordinea: `tub` (linia mediană și grosimea nervilor și vaselor din Z-Anatomy), `rep_b` (trunchiul), `rep_m` (măduva ca o singură suprafață, lipită de bulb), `rep_t` (toți nervii și vasele ca tuburi continue, cu traseu refăcut lângă trunchi pentru III, IV, V și VI, radicele și coada de cal), `rep_s` (calea olfactivă, chiasma și cei patru nuclei trigeminali), `rep_n` (nucleii profunzi și hipofiza), `ex_mesh3` și `ex_cx` cu argumentul `L` sau `R` (scoarța fiecărei emisfere; cele două rezultate se unesc în `b_cortex.pkl`), apoi `pack`. Structurile noi se adaugă numai la sfârșitul listei, pentru că hărțile secțiunilor folosesc numărul de ordine.

**Verificarea generală** (25 decembrie 2026) a adus trei pași. `rep_x` așază nucleii mici ai trunchiului după jaloane citite pe feliile creierului ex vivo, reface fața posterioară a bulbului, nucleii septali și fastigiali, stria terminală, fornixul și claustrul. `m_sect` fixează până la ce segment coboară fiecare tract medular (rubrospinal, tectospinal și reticulospinal lateral până la C8, corticospinal anterior și fasciculul longitudinal medial până la T6), iar `rep_v` ridică tracturile 3D din aceleași contururi, deci secțiunea și modelul coincid. `ex_cx` unește bucățile aceluiași girus, iar `alb_leg` pe cele ale fasciculelor din masa albă. `poz_tal` se rulează ultimul, după `alb_tal` și `cbl_tal`, și aduce toate acestea în etichetele secțiunilor. Șanțurile pot rămâne întrerupte: plicile de trecere există și în realitate.

**Structuri adăugate după verificare.** `rep_y` aduce nucleii parabrahiali, nucleul tegmental laterodorsal și formația reticulară a mezencefalului și a punții orale din Atlasul Harvard al rețelei de trezire (AAN 2.0), așază după repere formația reticulară a punții caudale și a bulbului, segmentează nucleii pontini din creierul ex vivo la 0,2 mm și urmărește venele cerebrale profunde prin lumenul lor de pe scanare. Tot el mută sinusul drept, sinusul occipital și sinusul sagital inferior pe marginile tentoriului și ale falxului, fiindcă în Z-Anatomy treceau prin țesut. `rep_z` adaugă plexul cervical, nervul frenic, trunchiul vagal anterior și arterele spinale. `noi_tal` pictează nucleii noi în secțiuni, după `poz_tal`.

**Relieful trunchiului și al măduvei.** Ordinea: `rel1`, `rel2`, `rel3`, `rel4`, `rel5`, apoi `pack`, `taieturi bs`, `taieturi ms`, `taieturi scrie`. `rel1` ia zona trunchiului din scanarea ex vivo la 0,2 mm și distanța până la suprafața veche; se rulează o singură dată, pe suprafața dinainte de relief. `rel2` pleacă de la suprafața segmentată și adaugă reperele: piramide, decusație, olive, pedunculi, fosa interpedunculară, șanțul bazilar, coliculi, fosa romboidă cu reliefurile ei, tuberculii gracil și cuneat, șanțurile. Pozițiile sunt măsurate pe feliile scanării și pe nucleii de dedesubt; șanțurile care sunt închise pe creierul scanat au fost redeschise acolo. `rel3` extrage suprafața și o împarte în structuri. `rel4` ridică măduva din contururile PAM50, cu fisura mediană anterioară, șanțurile median posterior, posterolateral, intermediar posterior (până la T6) și anterolateral, aceleași și în `maduva-sectiuni.json`. `rel5` face radicelele pe toată lungimea măduvei, ligamentele dințate, nucleul olivar inferior plisat (segmentat din nou din scanare) și cele 25 de structuri noi. Adâncimea șanțurilor, dungile fine de fibre, numărul radicelelor pe segment și ligamentele dințate sunt ilustrative, nu măsurate. În `js/atlas.js`, trunchiul are două feluri de părți, cerute separat: „Arată relieful” (grupul `bs`) și „Arată nucleii”.

**Nucleii profunzi, coloana și ochiul.** Ordinea: `ad1 s|d`, `ad2 s|d`, `ad4 s|d`, `ad3 s|d refa`, `hip2`, `hip1 s|d`, `neted s|d`, `supl`, `rep_zs`, `trunchi nuclei|vase|alba-s|alba-d`, `pack`, apoi `ad_tal` și `trunchi_tal`. Primii pași pornesc de la formele dinaintea lor, deci `ad3` se rulează cu `ATLAS` spre un folder cu datele vechi (`citire.py`).

- `ad1` împarte zona profundă a scanării ex vivo la 0,2 mm în 14 țesuturi și nuclei, după luminozitatea locală și distanța față de formele vechi. `ad2` duce conturul la jumătatea trecerii dintre interior și exterior, urmărește claustrul ca pe o foaie subțire și găsește punțile cenușii caudolenticulare. `ad4` urmărește coada nucleului caudat pe peretele atriului și în tavanul cornului temporal, după câteva repere citite pe felii. În emisfera stângă capătul ei din față nu se mai distinge, așa că se oprește mai devreme.
- `ad3` face suprafețele. Caudatul, putamenul, nucleul accumbens, palidul, talamusul, hipocampul, amigdala, hipotalamusul, nucleul subtalamic, substanța neagră și nucleul roșu au conturul exterior din scanare. **Granițele din interior (nucleii talamici, hipotalamici și amigdalieni, câmpurile hipocampului) nu se văd pe scanare**: vin din aceleași atlase ca înainte și au fost mutate odată cu întregul lor. Nucleul reticular al talamusului este un înveliș de circa 1,2 mm pus pe fața dinspre capsula internă (`fid` = `R`), nu o segmentare.
- Claustrul și punțile caudolenticulare au forma simplificată, ca să se poată citi: claustrul este o lamă cu marginea netezită, iar fiecare punte este un cordon neted care urmează cel mai luminos drum din scanare dintre caudat și putamen (`punti` din `ad3`). Traseele sunt din scanare; grosimea și numărul lor sunt orientative.
- `hip2` și `hip1` refac hipotalamusul pe scanarea la 0,2 mm. **Din scanare vin** peretele ventriculului III și podeaua, corpii mamilari, coloana fornixului, tractul mamilotalamic și chiasma optică. **Granițele dintre nucleii hipotalamici nu se văd pe scanare**: regiunea este împărțită fără goluri între nucleii din atlasul Neudorfer, așezați după reperele de mai sus. Cei doi lobi ai hipofizei sunt împărțiți descriptiv, după forma cunoscută.
- `lamina-medullaris-interna-thalami` este pusă de `ad3` pe granița dintre grupul medial, cel anterior și cel lateral, și se desparte în jurul nucleilor intralaminari (`fid` = `R`). Nu este segmentată.
- `neted` face formele finale. Conturul fiecărui nucleu profund mare este netezit la scara de 1-2 mm, cu volumul păstrat (caudatul pierde circa 6%), iar granițele dintre părți sunt netezite cu volumul fiecărei părți păstrat, înainte de a scoate lama medulară. Suprafața întregului este apoi tăiată exact pe granițe. **Neregularitățile mai mici de atât din scanare nu se mai văd în model**; rămân în imaginea secțiunilor. Coada nucleului caudat este un cordon neted de-a lungul axei ei măsurate.
- `supl` adaugă din Z-Anatomy vertebrele C3-L5, discurile intervertebrale, cei șapte mușchi extrinseci ai fiecărui ochi și inelul tendinos comun și reface la rezoluție mai mare craniul, ochiul și urechea. Vertebrele sunt un model de referință, nu coloana aceluiași om.
- `rep_zs` strânge rezultatele; `ad_tal` redesenează nucleii în etichetele secțiunilor. Părțile talamusului, hipotalamusului, hipocampului și amigdalei stau în `data/nuclei-parti.bin`, care se încarcă numai când sunt cerute.
- `trunchi` netezește formele rămase aspre: nucleii trunchiului și ai cerebelului, chiasma, fornixul, mușchii ochiului și masele adânci de substanță albă. Pornește de la o copie a datelor dinaintea lui (`ATLAS`). Nucleii pontini sunt în scanare insule despărțite de fibre; conturul lor este închis la 1,1 mm, deci forma desenată este mai mare decât țesutul măsurat, iar volumul din fișă este cel măsurat. `trunchi_tal` aduce aceleași contururi în secțiuni.
- `trunchi vase` corectează o nepotrivire dintre surse: arterele vin din Z-Anatomy, trunchiul din creierul ex vivo, iar bazilara și vertebralele intrau până la 6-7 mm în punte și bulb. Ele sunt mutate înainte, împreună cu ramurile lor (cel mult 8 mm), exact cât să stea între suprafața punții și clivus, iar plexul venos bazilar este o foaie subțire pe clivus. Traseul și ramurile rămân cele din sursă; distanța exactă până la trunchi este orientativă. Tot aici, cotul în unghi drept al nervului vag stâng din modelul-sursă devine o curbă.
- Culorile nucleilor nervilor cranieni urmează regula din secțiunea măduvei: motor cu roșu, senzorial cu albastru, iar parasimpaticul cu ocru. În vederea „Nervii cranieni” nervii sunt desenați până la circa 1,5 cm de trunchi (2,6 cm pentru nervul optic și trigemen); ales sau izolat, un nerv apare întreg.

**Fețele de tăietură.** Suprafețele scoarței, cerebelului, trunchiului și măduvei sunt subțiri, deci o piesă scoasă ar părea goală. Rezultatul este în `data/taieturi-*.bin`, descris de `data/taieturi.json`, și se încarcă numai când o piesă este ascunsă sau izolată (`aplicaTaieturi` din `js/atlas.js`). Fiecare petic știe între ce două structuri se află și apare când numai una dintre ele este vizibilă.

- Emisferele: `median2` L și R pornește din planul median al scanării la 0,1 mm și înaintează până la primul țesut, deci relieful și imaginea feței mediane (`median-*.webp`) sunt cele ale creierului real. `taieturi2` L și R împarte volumul în arii și un miez alb neted, cu aceleași câmpuri 3D pentru tăieturi și pentru marginile scoarței; urmează `taieturi2 fete L|R`, `taieturi2 textura L|R` (țesutul scanat la 0,5 mm, `tesut-*.webp`, din care shaderul citește culoarea fiecărui punct al tăieturii), `taieturi2 uneste`, `pack` și `taieturi scrie`.
- Cerebelul, trunchiul și măduva: `taieturi.py` cu `cbl`, `bs`, `ms`, apoi `scrie`.

Capetele deschise ale nervilor și ale nucleilor mici sunt închise de `inchide` din `pack.py`. După orice schimbare a formei scoarței, cerebelului, trunchiului sau măduvei, pașii de mai sus trebuie rulați din nou.

**Verificarea completă** (26 decembrie 2026). Ordinea, după pașii de mai sus: `ventri`, `plex`, `alba_cor`, `alba_forme s|d`, `nervi_cor`, `accesor`, `pack`, `ad_tal`, `trunchi_tal` și, la urmă, `final_tal`. Primii șase pornesc de la datele dinaintea lor (`ATLAS`).

- `ventri` (cu `ventri_masti`) reface sistemul ventricular din scanarea la 0,2 mm: segmentarea spune care ventricul este, imaginea dă conturul lichidului. Înainte lipseau coarnele temporale, iar apeductul era rupt. Unde lumenul cornului temporal este o fantă închisă, drumul este urmat prin locul cel mai întunecat, deci lățimea lui este orientativă. `plex` ia plexul coroid din franjurii luminoși văzuți în lichid și îl ține în întregime înăuntrul ventriculului.
- `alba_cor` corectează harta substanței albe: genunchiul, trunchiul și spleniul corpului calos până la unghiul ventriculului, scoarța trecută greșit pe peretele ventriculilor (circa 8 cm³), piciorul pedunculului cerebral trecut la insulă și la lobul temporal. `alba_forme` desenează regiunile schimbate.
- `nervi_cor` reface plexul brahial (fasciculele lateral și medial, cele două rădăcini ale nervului median, originea nervilor musculocutanat și axilar) și leagă ramurile care se opreau la câțiva milimetri de trunchiul lor. `accesor` așază nucleul nervului accesor în cornul anterior, de la decusație până la C5.
- `final_tal` aduce toate acestea în etichetele secțiunilor. Palidul, substanța neagră, nucleul roșu și nucleul subtalamic sunt bogate în fier și apar întunecate, așa că pragul de luminozitate le scotea din etichete; acum sunt pictate după forma lor.

**A doua verificare** (26 decembrie 2026). Două verificări independente, una după surse și una vizuală, au dat 73 de puncte, corectate cu scripturile de mai jos. Datele de pornire sunt cele ale primei verificări (`ATLAS`), iar `pack` aplică fișierele `out/rep_*.pkl` în ordinea numelui.

- Nucleii și ventriculii: `contururi`, `tras` și `neted` desenează după imagine, apoi `hipocamp`, `caudat`, `sept`, `ventricule`, `rep_zw_nuclei`, `insula` și `forme_rupte` (claustrul, plexul coroid, discul C6-C7, mușchii ochiului).
- Substanța albă: `masa` și `masa_forme` împart masa albă a emisferei, `masa_insule` și `masa_aschii` înlătură bucățile rătăcite, `radiatii` calculează radiația acustică și bucla Meyer, `rep_zy_cai` și `linii` reașază căile.
- Nervii: `nervi2` (cu `nervi2_date` și `nervi2_corp`) reface traseele care treceau prin oase sau vase, nervii laringei recurenți și trunchiul simpatic. `chiasma` reface nervii, chiasma și tracturile optice, iar `chiasma_imagine` le aduce în imaginea secțiunilor.
- Craniul și vasele: `oase_craniu`, `meninge` și `artere` le așază pe creierul scanat, cu canalele osoase deschise.
- Cerebelul: `ventricul4`, `dintat`, `cerebel2` și `vermis` (fisurile vermisului, citite pe cinci planuri sagitale). `cordon` găsește măduva pliată a piesei scanate, ca să nu mai primească nume de lobul.
- Fețele de tăiere: `taieturi`, `taieturi2` și `taieturi_bs`.
- Etichetele secțiunilor: `ultim_tal vol fara_corectii`, apoi `insule_etichete` (bucățile aflate departe de structura lor) și din nou `ultim_tal`, pentru toate cele 480 de planuri și pentru volumul de 0,5 mm.

**A treia verificare** (26 decembrie 2026). Varianta publicată a fost recitită încă o dată, după surse și vizual, iar corecturile sunt în scripturile de mai jos.

- Oasele și nervii capului: `rep_zzzz_baza` și `oase_craniu` (orbita, fisura orbitară superioară, urechea internă), `oase_scoarta` (osul retras unde atingea scoarța), `artere_adanci` (arterele care tăiau prin girusuri), `ram_meningeu` (ramura meningee a nervului maxilar merge pe dura fosei mijlocii, nu pe fața din afară a osului), `glanda_os`.
- Trunchiul: `simpatic` (lanțul simpatic trece prin fața capetelor de coastă, cu ramurile comunicante la nervul spinal), `radacina_t1` (rădăcina T1 ocolește coasta întâi), `contacte_os` (nervi și vase care intrau 1-3 mm în oase; căutarea se face pe toate oasele).
- Substanța albă: `masa_fin`, `strat` (stratul sagital și tapetumul, citite pe scanare), `ventr_alb`, `toarta` și `rep_zzzz_forme`. `rep_zzzz_optica` oprește radiația optică în corpul geniculat lateral. `zona` închide fantele din zona incerta, iar `ca4_punte` leagă bucățile lui CA4.
- Cerebelul în secțiuni: `cbl_lumina` separă scoarța de substanța albă după luminozitate, iar `lobuli_fisuri` așază hotarele lobulilor pe fisurile văzute pe scanare.
- Etichetele secțiunilor: `ultim_tal vol fara_corectii`, `insule_etichete`, `etichete_fin` (piciorul peduncular până la punte, septul, capsula extremă, bucățile rătăcite) și din nou `ultim_tal`.

**A patra verificare** (26 decembrie 2026). Încă o recitire după publicare. Atlasul are acum 1246 de structuri.

- `perforata` construiește substanța perforată anterioară, pe ambele părți, după conturul citit pe scanare; `taieturi3` îi face fețele de tăiere. Forma ei este văzută pe un singur creier, unde cea dreaptă iese la jumătate din volumul celei stângi (163 față de 319 mm³).
- `urechea`: labirintul și cohleea și-au recăpătat forma din sursă și stau sub fața stâncii temporale, fără să atingă condilul mandibulei. Poziția lor față de creier rămâne orientativă, fiindcă osul vine de la altă persoană.
- `intercostali` (nervii trec pe sub coaste, nu prin ele, și se opresc înainte de stern), `contacte2` (nervul toracic lung și rădăcinile toracice), `legaturi_t` (capetele lor rămân lipite), `striate`, `ajustari` (vena bazală, nervul pietros mare).
- `masa_retus` și `masa_forme` (hotarele substanței albe de sub putamen, din insulă și de la baza creierului), `planum` (cuta mototolită din planum temporale stâng), `genicul` (corpii geniculați laterali, închiși).
- `acord_sectiuni` compară fiecare nume din cele 480 de secțiuni cu volumul de 0,5 mm și îl înlocuiește dacă acea structură nu se află la mai puțin de 1,5 mm.
- Recitirea variantei publicate: `urechea` mută și pereții meatului acustic intern odată cu urechea, așa că nervii VII și VIII rămân în canal, iar `ajustari` readuce nervul pietros mare pe fața din față a stâncii. `etichete_fin` și `masa_retus` scot numele de substanță albă din șanțurile închise, acolo unde se ating fețele a două circumvoluțiuni (circa 33.000 mm³): țesutul ia numele scoarței vecine, iar lichidul rămâne fără nume. Banda de sub putamen și accumbens a trecut de la brațul anterior al capsulei interne la substanța albă a lobului frontal.
- A cincea verificare: hotarul dintre scoarță și substanța albă se citește local, față de scoarța alăturată (`pliuri`, `santuri`, `margini`). Pliurile strânse fără lichid între maluri și stratul mai închis din cortexul entorinal au nume de scoarță, iar miezul alb din vârful girilor, substanța albă de pe planul median și stratul subțire de sub cornul temporal și-au primit numele înapoi. Numele scoarței din secțiuni este pus de acord cu piesele 3D. `sub_scoarta` retrage substanța albă care ieșea prin scoarță, iar `ajustari` ridică podeaua meatului acustic intern drept, cu nervii VII și VIII.
- A șasea verificare: corecturi locale, fiecare într-un loc văzut pe scanare (`retusuri`), fără o regulă nouă pe tot creierul: scoarța feței mediale drepte de lângă planul median are din nou nume de dreapta, țesutul cenușiu de sub coada hipocampului nu mai poartă nume de substanță albă, iar substanța albă din girul temporal transvers stâng, de sub cornul temporal stâng și din trei vârfuri de giri și-a primit numele înapoi. Lichidul și vasele dintre corpul calos și girul cingulat nu mai poartă numele corpului calos.
- A șaptea verificare: fața mediană a girului cingular, de la genunchiul corpului calos până la splenium, este citită din scanarea la 0,2 mm (`fata_mediala`) și cusută la restul scoarței, care rămâne neatins. Suprafața de șablon trecea prin fisura interemisferică și lăsa în stânga un șanț care nu există, iar marginea de jos a girului era cu 2-3 mm prea sus. În spatele spleniului șanțul corpului calos trecea prin mijlocul scoarței istmului; acum stă pe marginea corpului calos, ca în scanare. Acolo unde girurile celor două emisfere se ating, fisura nu se vede pe scanare, așa că hotarul dintre ele este netezit. `median2_margine` oprește peretele median la marginea de sus a corpului calos, iar `retusuri` dă corpului calos partea de jos a spleniului și substanța albă de sub șanțul lui, care purtau nume de lob parietal.
- A opta verificare: amigdala se oprește în față la linia albă care o desparte de scoarță (`amigdala_fata` o găsește pe scanare, ca drum de intensitate minimă între puncte citite cu ochiul); ce era în fața liniei și purta nume de nucleu amigdalian este scoarță. Banda albă dintre aria subcalosă și nucleul accumbens nu mai ține de nucleu, iar lichidul din jurul bulbului, din spatele glandei pineale și de sub fornix nu mai poartă nume de țesut. `hotare3d` mută formele 3D ale amigdalei și ale nucleului accumbens pe aceleași linii, `foi_sterse` scoate foile suprafeței de șablon rămase în interiorul altor structuri, iar `taieturi3` trece fețele de tăiere pe marginea acestor nuclei. Fișa structurii spune „Volum în atlas” când forma a fost corectată după scanare (`va` în `atlas.json`) și „Volum în sursă” când numărul vine direct din baza de date.
- A noua verificare: masca scanării avea goluri, așa că țesutul din profunzime apărea negru, ca lichidul, în unele secțiuni; `imagini_pline` le redesenează din scanarea fără mască. Ventriculii laterali (`ventri_lumen`), fimbria (`fimbria`), nucleul olivar inferior cu pliurile lui (`oliva`), coliculii inferiori, substanța cenușie centrală și comisura posterioară (`tectum`), glanda pineală (`pineala`), habenula și stria medulară (`habenula`), coloanele fornixului, tractul mamilotalamic și septul pelucid (`columne`), stria terminală și nucleul patului ei (`terminala`) sunt retrasate pe scanarea la 0,2 mm: formele vechi, venite din atlase de probabilitate, ieșeau pe alocuri în ventriculi. Suprafața posterioară a mezencefalului ajunge la marginea reală a tectului (`tectum_fata`). Peretele apeductului ține acum de mezencefal, nu de tect. `neted_plasa` netezește formele noi fără să le micșoreze. Aceleași contururi dau și numele din secțiuni.
- A zecea verificare (`sant_ponto`, `punte_lobuli`, `bulb_fata`, `cbl_firimituri`, `rest_subcalosal`, pasul 19 din `retusuri`): suprafața punții ieșea până la 4 mm peste foliile mediale ale lobulilor I–IV; puntea, pedunculul cerebelos superior și lobulii stau acum pe malurile șanțului real dintre ele. Olivele, piramidele, tuberculii și marginea bulbului sunt mutate pe marginea țesutului de pe scanarea la 0,2 mm (abaterea mediană era 0,5 mm, cea mai mare 2,4 mm); relieful lor se păstrează, pentru că pe exemplarul scanat vasele și pia mater au turtit șanțurile, iar sub z = −60 mm forma rămâne cea îndreptată. Ventriculii laterali se opresc la fețele septului pelucid. Toate piesele stau pe aceeași rețea de 0,003 mm, așa că între piesele vecine nu mai rămân fire de lumină. În secțiuni, țesutul de pe fața de jos a corpului calos și a fornixului are acum nume, iar șanțurile subțiri dintre foliile cerebelului, care purtau numele substanței albe, au primit numele lobulului (`acord_sectiuni`).
- A unsprezecea verificare (`nricp`, `nume_fine`, `taieturi_limba`, reluate `punte_lobuli`, `cbl_firimituri`, `rest_subcalosal`, `acord_sectiuni`): pedunculii cerebeloși superiori sunt potriviți pe marginea țesutului de pe scanare printr-o deformare netedă (energie de încovoiere, abatere mediană 0,05 mm), așa că nu mai rămân cute pe fața lor și nici creste pe lobulii I–IV. Capătul lor alb din cerebel are aceeași formă netedă în ambele părți. O limbă a ariei subcalosale stângi, aflată în insulă, a trecut la partea anterioară a șanțului circular. În secțiuni sunt refăcute, după scanarea la 0,2 mm, numele câtorva locuri mici: genunchiul capsulei interne de lângă stria terminală, plexul coroid de la gaura interventriculară (în ventricul), fimbria de sub fisura coroidiană, vălul medular superior, vârful pedunculului superior și marginea nucleilor trigemenului dinspre lichid. Bucățile mici de nume aflate la peste 4 mm de forma 3D a structurii lor au primit numele țesutului din jur (92 mm³).
- A douăsprezecea verificare (pasul g din `nume_fine`, `acord_sectiuni`, reluate `rest_subcalosal` și `taieturi_limba`): lichidul nu mai poartă nume de țesut. Pe scanarea brută lichidul are semnalul 46, iar fiecare structură are pragul ei, între lichid și partea cea mai închisă a interiorului ei (`prag_lichid.json`); țesutul mai subțire de 1,2 mm din cisterne (vase, fire de pie) nu mai ține de mezencefal, de pedunculi sau de hipocamp. Regula s-a aplicat în toate cele 480 de secțiuni, dar au rămas pete de gel pe suprafața emisferelor, rezolvate la verificarea următoare. Genunchiul capsulei interne are, lângă linia mediană, aceeași limită în stânga și în dreapta (media celor două). Fâșia de 0,3 mm care lega aria subcalosală stângă de insulă, un rest al marginii scoarței lipit de substanța perforată anterioară, este scoasă, iar fețele de tăiere sunt tăiate drept la x = −24,3 mm.
- A treisprezecea verificare (`ramuri_albe`, `prag_imagine`, pasul i din `nume_fine`, `acord_sectiuni`): în jurul creierului scanat este și un gel cu semnalul 85–125, șters din imaginea curățată, dar rămas cu nume de scoarță (polul temporal drept, marginea de jos a cerebelului, suprafața emisferelor). Acum contează și imaginea: structurile al căror interior este mai luminos decât lichidul nu mai au nume acolo unde imaginea arată lichid (`prag_imagine.json`). Rămâne un pixel (0,2 mm) la margine, iar excepție este polul frontal, unde scoarța însăși are semnal slab. În partea din spate a cerebelului, mai ales în stânga, ramuri groase ale arborelui vieții purtau numele lobulului, fiindcă semnalul scade acolo; sunt găsite după raportul dintre semnal și scoarța din jur și au numele corect (582 mm³ după a paisprezecea verificare, care a scos scoarța prinsă la vârfuri). Golurile fără nume dintre substanța neagră, baza pedunculului cerebral și pie sunt completate. Artera cerebrală posterioară stângă nu mai poartă numele pedunculului, iar vârful posterior al ariei subcalosale stângi are nume pe toată pata; limba brațului anterior al capsulei interne drepte rămasă medial de genunchi ține acum de genunchi.
- A paisprezecea verificare (`mezencefal_nume`, `talamus_forme`, `membrane`, reluate `neted` pentru talamus, `rep_zw_nuclei`, `genicul`, `masa_forme`, `ramuri_albe`, `acord_sectiuni`): baza pedunculului cerebral acoperea și tegmentul, iar capsula internă lua o fâșie din partea de jos și laterală a talamusului. Hotarul dintre fibre și substanța cenușie a fost urmărit pe scanarea la 0,2 mm, din milimetru în milimetru, pe ambele părți, și așezat pe linia de cumpănă a gradientului. Așa au ajuns la marginea lor reală nucleul ventral posterolateral, pulvinarul inferior, corpii geniculați, zona incerta și colțul posterior al piciorului peduncular. Nucleul reticular este o foaie continuă de 0,6–2 mm între talamus și capsula internă, de la polul anterior până la pulvinar și până la z ≈ 19 mm; înainte se oprea la z ≈ 12 mm. Aceleași hotare sunt în secțiuni și în formele 3D. Fața medială a uncusului are numele scoarței ei, iar membranele de sub polul temporal drept și din fața lobulului VIIIB drept rămân fără nume. La ramurile arborelui vieții pragul se ia pe loc, la jumătatea drumului dintre miezul ramurii și scoarța vecină. Ordinea: `mezencefal_nume` și `membrane` (pe volumul de 0,5 mm dinainte), `neted s th`, `neted d th`, `rep_zw_nuclei`, `genicul`, `talamus_forme masa zona`, `masa_forme`, `pack`, `ultim_tal`, `acord_sectiuni`.

**Culorile.** Implicit, modelul folosește culorile unui creier irigat (scoarță roz-roșiatică, cerebel brun, trunchi bej-piersică, nervi gălbui), definite în `js/atlas.js`: `TESUT` este culoarea fiecărui grup, `URMA` cât se păstrează din culoarea de atlas a structurii, `SEPARATE` cât se păstrează când părțile unui întreg sunt arătate separat, iar `ANUME` culorile câtorva structuri care se recunosc după culoare (substanța neagră, plexul coroid). Butonul cu paletă arată culorile din `atlas.json`. Secțiunile folosesc aceeași paletă. În secțiuni, opțiunea „Deosebește nucleii și structurile profunde” (pornită implicit) dă fiecărui nucleu, comisură și ventricul culoarea din `DISTINCT` și îi scrie numele pe felie; scoarța și substanța albă rămân în culoarea țesutului. Vederile cu `et0: false` nu o folosesc.

**Suprafața și numele.** Grăuntele de țesut (`GRAUNTE` din `js/atlas.js`) este un zgomot calculat, doar pentru aspect; nu vine dintr-o măsurătoare. Părțile talamusului, hipotalamusului, hipocampului și amigdalei au granița desenată ca o linie subțire (cu `li` = 2, octetul `ao` al fiecărui vârf ține distanța până la graniță, 0-2,5 mm, iar `matSolid` trage din ea o linie de grosime constantă); `DESFACUT` dă câte o culoare fiecărui grup de nuclei, iar părțile aceluiași grup au nuanțe apropiate. `numeLiber` numește structurile care ocupă cel mai mult din ecran: scena se desenează o dată foarte mic, cu câte un cod de culoare pe structură, după ce imaginea se oprește. Numele care încape se scrie direct pe structură (întreg sau codul consacrat din `COD`, de exemplu VPL), iar restul primesc o linie spre margine.

## Cât de sigură este fiecare formă

Câmpul `fid` din catalog, afișat și în fișa structurii:

| Cod | Înseamnă |
|---|---|
| `S` | segmentată din date IRM |
| `T` | reconstruită prin tractografie: traiect probabil, nu axoni individuali |
| `L` | traseu calculat prin substanța albă a creierului scanat, între două capete cunoscute (radiația acustică; `src` = `Y`) |
| `M` | model al unui singur corp de referință |
| `A` | aproximată: sub 20 mm³ în sursă |
| `R` | așezată pe imaginile creierului ex vivo, după repere, cu formă simplificată (nucleii nervilor cranieni, locus coeruleus, nucleii gracil, cuneat și olivar superior, nucleii septali și fastigiali) |
| `P` | poziție schematică (nucleul propriu, nucleul intermediolateral, canalul central, tracturile Lissauer și Flechsig, nucleul nervului accesor) |

Tot cu `P` sunt plexul cervical, nervul frenic, nervii laringei recurenți, trunchiul vagal anterior (parte din nervul vag stâng), arterele spinale longitudinale și fasciculele lateral și medial ale plexului brahial: Z-Anatomy nu le conține, iar traseul lor a fost ales după vertebrele, mușchii, vasele, inima și diafragma din același model (`src` = `X`).

Lipsesc din surse: ramurile posterioare ale nervilor spinali, aria preoptică laterală și eminența mediană, arahnoida, pia mater și cisternele.

## Spațiul de coordonate

Totul este în milimetri: x crește spre stânga, y în sus, z în față. `meta.T` din `atlas.json` este matricea 3×4 (pe rânduri) care duce din MNI152NLin2009cAsym în acest spațiu. Creierul este adus aici prin transformarea afină `T`; nervii, vasele și dura mater din modelul corpului au fost deformate ușor ca să se potrivească la trunchi și chiasmă. Măduva urmează curbura coloanei, cu segmentele potrivite după discurile intervertebrale.

## Formatul datelor

`atlas.json` are `meta` și `structuri`. Câmpurile unei structuri:

`id`, `ro` și `la` (nume), `s` (`s`, `d`, `v` sau gol), `g` (grup), `src` (sursă), `fid`, `c` (culoare), `f` (fișierul `.bin`), `o` (poziția în fișier), `nv` (vârfuri), `nt` (triunghiuri), `ln` (număr de linii, la căi), `nn` (are normale), `b` (colțul minim și dimensiunile cutiei), `p` (centrul în MNI), `vol` (mm³ în sursă), `cnt` (linii de flux), `cp` (pagini din curs), `n` (notă), `ao` (are umbrire calculată), `w` (4: indicii au 32 de biți), `asc` (ascunsă la pornire, fiindcă există o variantă mai bună; identificatorul rămâne valabil).

Fiecare `.bin` este comprimat gzip. Un șir de n valori pe 16 biți se scrie ca n octeți inferiori, apoi n octeți superiori. De la poziția `o`:

1. la căi, lungimea fiecărei linii (`ln` valori);
2. x, apoi y, apoi z: diferențe față de vârful precedent, codate zigzag, modulo 65536; poziția în mm este (`q` + valoarea) × `h`, cu `h` = 0,003 mm dacă lipsește. Toate piesele stau pe aceeași rețea, așa că marginile comune se potrivesc exact;
3. dacă există `nn`, trei șiruri de câte `nv` octeți cu diferențele normalelor;
4. dacă există `ao`, un șir de `nv` octeți cu diferențele luminii: cât de adânc în șanț este fiecare vârf. Dacă există și `li`, bitul cel mai mic este 1 la vârfurile de pe granița cu altă arie;
5. la suprafețe, trei șiruri de câte `nt` valori: i0 ca diferență față de triunghiul precedent, i1 − i0, i2 − i0. Când `w` este 4, fiecare valoare are patru octeți, separați la fel.

Secțiunile au două trepte:

- **Volumul de 0,5 mm**, arătat cât timp se mișcă cursorul. `irm.json` dă dimensiunile (`dim`: x, y, z), poziția în MNI a primului voxel (`org`), mărimea voxelului (`pas`) și mozaicul: fiecare `irm-N.webp` conține `col` × `rand` felii orizontale, de jos în sus. `etichete.bin` dă, pentru fiecare voxel, numărul de ordine al structurii în `atlas.json` (de la 1; 0 înseamnă nimic). Se reface cu `construire/vols2.py`.
- **Secțiunile fine**, din scanarea originală de 100 µm: `data/sectiuni/x-3.webp` este planul sagital x = -3 mm (MNI), la 0,1 mm pe pixel, iar `x-3.bin` structurile de pe el, la 0,2 mm. Există câte una pentru fiecare milimetru din x, y și z și se încarcă doar cea la care se oprește cursorul. Formatul `.bin` (gzip): lățime, înălțime, numărul de structuri și lista numerelor lor, toate pe 16 biți, apoi un octet pe pixel, ca diferență XOR față de rândul de deasupra. Se refac cu `hd_conv`, `hd_baza` și `hd_scrie`. Modelul se taie abia după ce imaginea planului este gata. Dacă placa video nu poate desena secțiunea, `js/atlas.js` o compune cu procesorul, cu același aspect; `?simplu` la sfârșitul adresei cere direct varianta aceasta. La o schimbare de cod se schimbă și `?v=` din `index.html`, ca telefoanele să nu păstreze fișierele vechi.
- **Talamusul, hipotalamusul, hipocampul și amigdala** apar implicit ca o singură structură pe fiecare parte (`thalamus-s/-d`, `hypothalamus-s/-d`, `hippocampus-s/-d`, `corpus-amygdaloideum-s/-d`), și în 3D, și în secțiuni. Hărțile de etichete păstrează părțile; `js/atlas.js` le unește la afișare. Nucleii și segmentele se văd separat în vederile lor, cu butonul „Arată nucleii” sau „Arată segmentele”, ori când este aleasă o parte. Suprafețele talamusului, hipocampului și amigdalei sunt făcute de `construire/b_tal.py`, iar golurile dintre părți sunt completate în secțiuni de `construire/hd_tal.py`, rulat ultimul.
- **Masa de substanță albă** apare implicit întreagă. `construire/alb_reg.py` împarte fiecare emisferă în 24 de structuri (corp calos, forcepsuri, tapetum, capsula internă pe brațe, capsula externă și extremă, coroana radiată, centrul semioval, cingulum, fascicule, stratul sagital, substanța albă a lobilor), după densitatea fibrelor HCP1065 și distanțele la nucleii aceluiași creier. `rep_w.py` face suprafețele (`data/alba-regiuni.bin`, adus doar la cerere), iar `alb_tal.py` pune etichetele în secțiuni, după `hd_tal.py`. Identificatorii se termină în `-massa-alba-s/-d`. În secțiuni, împărțirea se oprește din „Deosebește și părțile substanței albe”.
- **Lobulii cerebelului** sunt benzi continue peste vermis. `construire/rep_c.py` pornește de la atlasul SUIT, transformă ordinea lobulilor (I-IV … X) într-un câmp neted pe suprafață și trasează granițele ca linii de nivel ale lui; `cbl_tal.py` aduce aceleași limite în secțiuni. Cele trei structuri ale unui lobul (`-s`, `-v`, `-d`) se aleg, se ascund și se izolează împreună.
- **Fibrele** au culori pe familii, din tabelele `FIBRA` și `FASCICUL` din `js/atlas.js`.
- **Girusurile împărțite de atlasul Destrieux în mai multe arii** (girusul frontal inferior, girusul cingular, girusul temporal superior, insula și șanțul precentral) sunt implicit o singură piesă: aceeași culoare, fără contururi în interior, o singură atingere, un singur decupaj. „Arată subdiviziunile” dă fiecărei părți o culoare proprie. În `js/atlas.js` au `gir: 1` în `ANSAMBLU`, iar `conturGirus` scoate din contur granițele interioare. ID-urile părților nu s-au schimbat; întregurile au ID-uri noi (`gyrus-frontalis-inferior`, `gyrus-cinguli`, `gyrus-temporalis-superior-totus`, `lobus-insularis`, `sulcus-precentralis`, cu `-s` și `-d`).
- **Celelalte structuri compuse** (lobii, cerebelul și nucleii lui, mezencefalul, puntea, bulbul, globul palid, hipofiza, corpul calos, comisura anterioară, fornixul, cingulul, fasciculul longitudinal superior, fibrele corticostriate și corticopontine, radiațiile talamice, tractul dentato-rubro-talamic, substanța cenușie și segmentele măduvei, ochiul, urechea) sunt unite tot la afișare, fără geometrie nouă: tabelul `ANSAMBLU` din `js/atlas.js` face din fiecare nod al arborelui un întreg cu identificator propriu (de exemplu `lobus-frontalis-s`, `mesencephalon-totum`), care nu apare în `data/atlas.json`. Tracturile măduvei rămân separate, colorate după sens (senzitiv albastru, motor roșu).

Dacă ordinea listei din `atlas.json` se schimbă, trebuie refăcute amândouă.

`maduva-sectiuni.json` are contururile măduvei la 158 de niveluri (`y` = înălțimea în corp), pentru o jumătate, în sutimi de milimetru: `c` conturul, `g` substanța cenușie, `gz` cornul anterior, zona intermediară și cornul posterior, `i` cornul lateral, `t` tracturile (cheile sunt numerele din PAM50, plus `L` Lissauer și `P` spinocerebelos posterior), `lin` și `lit` împărțirea pe segmente, `w` peretele. Se reface cu `construire/m_sect.py`. Tracturile senzoriale sunt albastre, cele motorii roșii, și în modelul 3D.

## Surse și licențe

Vezi [LICENTE.md](LICENTE.md). Pe scurt: atlasul poate fi folosit și distribuit necomercial, cu menționarea surselor.

## Cele cinci perspective

Peste modelul anatomic se așază histologia, fiziologia, farmacologia, morfopatologia și fiziopatologia: 101 pagini în română, fiecare legată de structurile din model. Butonul **Perspective** din bara de sus deschide lista pe discipline; adresa `#p/fiziologie/pa` deschide direct o pagină. Când selectezi o structură în model, fișa ei arată paginile care o tratează.

Fiecare pagină are un rezumat, afirmații cu sursa citată lângă fiecare, ce simplifică, întrebări de verificare și legăturile către aceeași temă la celelalte discipline (22 de lanțuri cauzale).

### Date și simulări

| Folder | Conținut |
|---|---|
| `date/pagini.json` | cele 101 pagini, cu sursele fiecărei afirmații |
| `date/harta.json` | harta subiectelor și lanțurile dintre discipline |
| `date/surse.json` | sursele, cu adresă; cele marcate `curs` sunt materialele de la facultate și nu sunt republicate |
| `date/farmacologie.json` | 105 afinități măsurate pe receptori umani, din Guide to Pharmacology 2026.4 (CC BY-SA) |
| `date/allen/` | 8 neuroni umani din Allen Cell Types: înregistrări patch-clamp și morfologii (uz necomercial, cu citare) |
| `date/lame/` | 71 de lame de histologie și patologie: din articole CC BY de pe PubMed Central și de pe Wikimedia Commons (domeniu public, CC0, CC BY, CC BY-SA); unele apar pe mai multe pagini, în total 100 de apariții. Limitele rămase sunt în `date/lame/lipsuri.md` |
| `date/modeldb/` | fișe ale modelelor ModelDB citite ca referință; codul original nu este republicat |
| `sim/` | simulările, scrise din ecuații: Hodgkin-Huxley, Nernst și Goldman, cinetică sinaptică, Hill cu antagonism competitiv, nucleii bazali, ionizarea anestezicelor |
| `date/molecule/` | 62 de receptori, canale, transportori și enzime din Protein Data Bank, orientate în membrană de baza OPM; refăcute cu `construire/microscop/molecule.py`. `supr/` are suprafața fiecărui lanț și peretele buzunarelor de legare, calculate din toți atomii cu `construire/microscop/suprafete.py` `miniaturi.bin` are 15 proteine cu câteva sute de triunghiuri fiecare, pentru sinapsă, refăcute cu `construire/microscop/miniaturi.py`. |
| `date/em/` | forme reale din microscopie electronică (H01, scoarță temporală umană): sinapse, neuropil, neuron piramidal, astrocite, microglie, oligodendrocit și o felie cu pozițiile a 30.858 de celule; refăcute cu `construire/microscop/neuropil.py` și `celule.py` |
| `date/morfologii/` | 10 neuroni reconstruiți (NeuroMorpho.Org, ModelDB, Allen), simplificați cu `construire/microscop/morfologii.py`; sursa și licența fiecăruia sunt în `manifest.json` |
| `js/microscop/` | zoomul din modelul anatomic în țesut, celulă, sinapsă, receptor și situl de legare |
| `verificare/` | cele patru verificări cerute și raportul lor |

Simulările rulează în pagină, din ecuații, nu din valori memorate. Teste: `node --test`. Verificările dinainte de livrare: `python3 verificare/verifica.py`, iar rezultatul este în [verificare/raport.md](verificare/raport.md).

### Privește de aproape

Simulatoarele nu au un panou separat, ci continuă modelul 3D. Se intră în ele în trei feluri: din fișa unei structuri atinse, la „Coboară în structură”, cu câte o lentilă pentru fiecare disciplină; apropiind foarte mult camera de o structură; sau din lista Perspective. În timpul coborârii, lentilele schimbă disciplina și păstrează nivelul, iar „Citește” deschide textul paginii cu sursele. La ieșire, atlasul revine la vederea și la structurile de dinainte. Traseul fiecărei pagini (structuri, căi, stadii de boală, niveluri, medicamente) este în `js/microscop/trasee.js`. Scenele sunt în `tesut.js`, `neuroni.js`, `sinapsa.js` și `molecule.js`, iar `motor.js` leagă nivelurile între ele.

- Real: receptorii și situsurile de legare (distanțele sunt măsurate în structura din PDB), neuronii care au numele reconstrucției la „Surse”, grosimea straturilor corticale, dimensiunile fantei și ale veziculelor, ordinea stadiilor Braak, impulsul (soluția Hodgkin-Huxley) și curba receptorilor din sinapsă.
- Schematic: restul celulelor, forma terminațiilor și a țesuturilor, numărul de celule, viteza animațiilor, drumul moleculelor până la receptor. Fiecare scenă își scrie simplificările la „Surse”.

Din fișa unei structuri se deschid numai paginile care au ce arăta în ea, iar primul nivel este întotdeauna țesutul ei: din talamus se intră în talamus, nu în măduva spinării. Regulile sunt în `js/microscop/loc.js` și sunt verificate pentru toate structurile de `test/loc.test.js`. Din lista Perspective, pagina își spune povestea întreagă, pe tot traseul.

### Ritmul și vocea

Fiecare pas rămâne pe ecran cât ia să fie citit, sau cât vorbește naratorul. Butonul cu difuzor pornește vocea; cu vocea pornită, simulatorul se oprește la sfârșitul nivelului. Textele rostite sunt în `construire/voci/replici.txt` și ajung în `date/voce/texte.json` prin `construire/voci/texte.py`. Înregistrările se fac cu Gemini, dinainte, și stau ca fișiere mp3 în `date/voce/`; site-ul nu conține nicio cheie. Până există înregistrările, textul este citit de vocea românească a dispozitivului, dacă are una.

Ca să se înregistreze: se adaugă o cheie din Google AI Studio ca secret al depozitului, cu numele `GEMINI_API_KEY` (Settings, Secrets and variables, Actions). Fluxul `Voci Gemini` rulează zilnic, la orice schimbare a textelor sau pornit de mână, înregistrează doar ce lipsește și trece la următorul model Google când unul își atinge limita zilnică. Același lucru se poate face local: `GEMINI_API_KEY=... python3 construire/voci/genereaza.py`.

### Licențe

Codul atlasului este sub aceeași licență ca restul repository-ului. Datele păstrează licențele lor: lamele au fiecare licența ei, afișată lângă imagine împreună cu autorul, sursa și modificările; o imagine CC BY-SA modificată se redistribuie sub aceeași licență; tabelele Guide to Pharmacology sunt CC BY-SA; înregistrările Allen sunt pentru uz necomercial, cu citare. Materialele de curs nu sunt incluse în repository.
