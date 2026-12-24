# Surse și licențe

Fiecare set de date își păstrează licența. Sursa fiecărei structuri este în câmpul `src` din `data/atlas.json`. Formele au fost modificate: simplificate, aduse în același spațiu, redenumite în română și latină.

| `src` | Ce conține | Sursa | Licența |
|---|---|---|---|
| `N`, `V`, `K`, `G`, `R` | nervi, vase, meninge, schelet, organe de simț, suprafața corpului | [Z-Anatomy](https://github.com/LluisV/Z-Anatomy), derivat din BodyParts3D, © The Database Center for Life Science | CC BY-SA 4.0 (BodyParts3D: CC BY-SA 2.1 JP) |
| | unele modele incluse în Z-Anatomy, University of Dundee | nervi cranieni; ureche internă | CC BY 4.0; CC BY-NC-SA 4.0 |
| `D` | cortex | fsaverage, FreeSurfer; parcelarea Destrieux și colab. 2010 | FreeSurfer Software License |
| `M` | nuclei subcorticali | MASSP 2.0, [Bazin și colab. 2020](https://doi.org/10.7554/eLife.59430) | CC BY 4.0 |
| `A`, `B`, `T`, `H` | ventriculi, trunchi, nuclei talamici, hipocamp și amigdală | segmentare FreeSurfer a șablonului ICBM 2009c, prin [TemplateFlow](https://www.templateflow.org) | vezi TemplateFlow, FreeSurfer și nota MNI |
| `C` | cerebel | [SUIT](https://doi.org/10.1016/j.neuroimage.2006.05.056), Diedrichsen și colab. | CC BY-NC 3.0 |
| `F` | căile substanței albe | HCP1065, [Yeh 2022](https://doi.org/10.1038/s41467-022-32595-4), din datele Human Connectome Project | CC BY-SA 4.0 |
| `P` | măduva spinării | [PAM50](https://github.com/spinalcordtoolbox/PAM50), De Leener și colab. 2018 | repository-ul sursă nu are fișier de licență; se citează articolul |
| `irm.bin` | imaginea IRM | ICBM 152 Nonlinear 2009c | nota MNI de mai jos |

Cerebelul și urechea internă au licențe care nu permit folosirea comercială, deci atlasul întreg este pentru uz necomercial. Datele derivate din surse CC BY-SA se distribuie mai departe sub aceeași licență.

## Nota pentru șablonul MNI

> Copyright (C) 1993-2004 Louis Collins, McConnell Brain Imaging Centre, Montreal Neurological Institute, McGill University. Permission to use, copy, modify, and distribute this software and its documentation for any purpose and without fee is hereby granted, provided that the above copyright notice appear in all copies. The authors and McGill University make no representations about the suitability of this software for any purpose. It is provided "as is" without express or implied warranty. The authors are not responsible for any data loss, equipment damage, property loss, or injury to subjects or patients resulting from the use or misuse of this software package.

## Cod

three.js este sub licența MIT (`vendor/LICENSE-three.txt`). Fonturile Alegreya și Alegreya Sans se încarcă de la Google Fonts (SIL Open Font License).
