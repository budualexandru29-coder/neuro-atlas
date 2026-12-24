# Date pentru atlas: ce lipsește și ce trebuie știut

## Nedescărcat
- **apw.umfst.ro**: intenționat.

## Lame: 71 de imagini, toate cele 31 de subiecte acoperite
37 vin din articole PubMed Central (CC BY), 34 de pe Wikimedia Commons (domeniu public, CC0, CC BY, CC BY-SA). Fișierele Commons au „_Commons” în nume. Cele 19 imagini Commons respinse, cu motivul, sunt în `lame/rezerva_commons.json`.

Limite rămase:
- **Organ Corti**: doar șoarece; pe Commons am găsit numai desene.
- **Placă motorie**: imaginea de microscopie electronică are 330 px lățime; restul este microscopie confocală.
- **Osteomielită**: os din jurul unei proteze de șold infectate, fără variantă pe Commons.
- **Encefalită herpetică și plex coroid**: doar imaginile din articole.
- **Corpi Lewy, sinapsă, microglie cu lectine**: imaginile Commons au sub 510 px lățime.
- La câteva imagini Commons specia sau colorația nu este precizată; `observatii` și `coloratie` spun acest lucru.
- Autorul și licența imaginilor Commons sunt cele declarate pe pagina fișierului; nu le-am putut verifica independent.
- Unele figuri din articole conțin și grafice sau scheme; `observatii` spune care panou se folosește.

## Allen Cell Types
- Licența permite uz necomercial, cu citare. Uzul comercial cere permisiune scrisă.
- Potențialele nu sunt corectate pentru potențialul de joncțiune lichidă de -14 mV.
- Țesutul vine din operații pentru epilepsie sau tumori.
- „Fast-spiking” este selecția noastră, după criteriile din manifest, nu o etichetă Allen.

## ModelDB
- Niciun model nu are o licență deschisă declarată. Ecuațiile și parametrii se pot reimplementa cu citare; fișierele originale nu ar trebui republicate în atlas fără acordul autorilor.
- În 5426, cineticile canalelor nu sunt în arhivă, fiind integrate în NEURON. Ecuațiile complete sunt în 87450.
- Viteza de 18,8 m/s nu apare ca valoare în fișierele descărcate; se ia din articolul din 1952.
