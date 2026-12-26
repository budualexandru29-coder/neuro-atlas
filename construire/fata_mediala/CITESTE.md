# Fața mediană a emisferelor, deasupra corpului calos

Suprafața pială de șablon trecea prin fisura interemisferică (șanț fals în girul cingular stâng) și stătea cu 1–5 mm prea adânc în dreapta.
Aici fața mediană dintre y −44…56 și z −14…50 (MNI), plus banda din spatele spleniului (y −51…−41), este citită din scanarea ex vivo la 0,2 mm și cusută la restul scoarței, care rămâne neatins.

Ordinea (din `scripts/fata_mediala/`):

1. `cg2.py` interiorul vechi al fiecărei emisfere pe o grilă de 0,3 mm
2. `cg3.py` scanarea și numele din secțiuni pe aceeași grilă
3. `cg4.py` funcții comune (măști, imagini de control)
4. `cg5.py` de care parte a fisurii este fiecare punct
5. `cg7.py` harta șanțurilor înguste
6. `cg6.py` interiorul nou al fiecărei emisfere
7. `cg8.py` distanța cu semn, trecută lin în forma veche la marginea zonei
8. `cg9.py L|R` suprafața nouă și cusătura cu cea veche
9. `cg11.py` netezirea zonelor în care girurile se ating, normalele și numele ariilor → `ex/pial_*.npz`, `ex/lab_*.npz`

După ele: `median2_margine.py`, `taieturi2.py L|R|uneste`, `fata_mediala_leg.py`, `pack.py`, `taieturi3.py`, `sub_scoarta.py`, `taieturi.py scrie`.

Ordinea întreagă: întâi numele pe voxeli (`amigdala_fata.py`, apoi `retusuri.py` la sfârșitul etichetării), după care `hotare3d.py`, `foi_sterse.py` și seria de mai sus. `taieturi3.py` citește volumul de nume final din fișierul dat în variabila `HARTA2`.
