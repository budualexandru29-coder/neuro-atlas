# Verificările dinainte de livrare

Rulat automat cu `python3 verificare/verifica.py`. Rezultat: 17 din 17 verificări trecute.

## 1. Modelul Hodgkin-Huxley reproduce viteza din articolul din 1952
- [TRECUT] Viteza calculată 18.73 m/s la 18,5 °C, față de 18,8 m/s raportată de Hodgkin și Huxley (1952, p. 530). Abatere 0.40 %, limita cerută 5 %.

## 2. Potențialele de echilibru și curbele doză-răspuns, față de calcule independente
- [TRECUT] E(K⁺), 4/140 mM: simularea dă -95.02 mV, calculul independent din ecuația Nernst dă -95.02 mV.
- [TRECUT] E(Na⁺), 145/12 mM: simularea dă 66.60 mV, calculul independent din ecuația Nernst dă 66.60 mV.
- [TRECUT] E(Cl⁻), 116/10 mM: simularea dă -65.51 mV, calculul independent din ecuația Nernst dă -65.51 mV.
- [TRECUT] Repausul prin Goldman-Hodgkin-Katz: simularea dă -69.51 mV, calculul independent dă -69.51 mV.
- [TRECUT] Curba Hill la concentrație egală cu EC50: 50.000 % din efectul maxim, așteptat 50 %.
- [TRECUT] Curba Hill la 3 × EC50: 75.000 %, așteptat 75 % pentru n = 1.
- [TRECUT] Antagonist competitiv, raport de doze 2 (Gaddum-Schild): efect 33.33 %, așteptat 33.33 %.
- [TRECUT] Conversia p → molar: p9 dă 1 nM.
- [TRECUT] Afinitățile din atlas: valoarea p și valoarea în nM din Guide to Pharmacology coincid prin p = 9 − log10(nM), pentru toate perechile verificate. Nepotriviri: 0.

## 3. Fiecare subiect din tematică are o pagină
- [TRECUT] 101 subiecte în hartă, 101 pagini scrise. Subiecte fără pagină: 0.
- [TRECUT] Fiecare pagină are rezumat, afirmații cu sursă, ce simplifică și întrebări. Pagini incomplete: 0.
- Pagini cu lipsuri declarate: 0.
- [TRECUT] Fiecare pagină este legată de cel puțin o structură din modelul 3D. Pagini nelegate: 0.
- [TRECUT] Toți identificatorii folosiți există în modelul anatomic. Identificatori inexistenți: 0.
- [TRECUT] Fiecare afirmație are cel puțin o sursă înregistrată. Afirmații fără sursă validă: 0.
- [TRECUT] Nicio afirmație nu citează o sursă necitită. Surse necitite, deci nefolosite: hh52.
- 511 afirmații în total, dintre care 84 (16 %) susținute numai de cursurile tale, restul confirmate din surse externe.

## 4. Atlasul răspunde la întrebări pe care nu le-am scris eu
- [TRECUT] 30 din 30 întrebări (100 %) au răspuns în pagina indicată, verificat prin cuvintele-cheie ale răspunsului. Limita cerută: 90 %.
- Întrebările vin din cazurile clinice ale lucrărilor practice și din tematica de fiziopatologie, scrise de cadrele didactice. Nu am primit o grilă de examen, deci setul este mic (30 de întrebări) și acoperă mai ales farmacologia și fiziopatologia.
