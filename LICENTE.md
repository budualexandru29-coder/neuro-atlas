# Surse și licențe

Fiecare set de date își păstrează licența. Sursa fiecărei structuri este în câmpul `src` din `data/atlas.json`. Formele au fost modificate: simplificate, aduse în același spațiu, redenumite în română și latină.

| `src` | Ce conține | Sursa | Licența |
|---|---|---|---|
| `N`, `V`, `K`, `G`, `R` | nervi, vase, meninge, schelet, organe de simț, suprafața corpului | [Z-Anatomy](https://github.com/LluisV/Z-Anatomy), derivat din BodyParts3D, © The Database Center for Life Science | CC BY-SA 4.0 (BodyParts3D: CC BY-SA 2.1 JP) |
| | unele modele incluse în Z-Anatomy, University of Dundee | nervi cranieni; ureche internă | CC BY 4.0; CC BY-NC-SA 4.0 |
| `E` | forma cortexului, cerebelului, substanței albe, trunchiului, ventriculilor și nucleilor bazali mari | [OpenNeuro ds002179](https://doi.org/10.18112/openneuro.ds002179.v1.1.0), [Edlow și colab. 2019](https://doi.org/10.1038/s41597-019-0254-8), 7 Tesla MRI of the ex vivo human brain at 100 micron resolution | CC0 |
| `E` | numele girusurilor și șanțurilor | parcelarea Destrieux și colab. 2010, prin prelucrările FreeSurfer publice ale seturilor OpenNeuro ds000001, ds000009 și ds000114 | CC0 (seturile OpenNeuro); FreeSurfer Software License (atlasul) |
| `U` | nucleii hipotalamusului, corpii mamilari, bandeleta diagonală | Neudorfer C, Germann J, Elias GJB, Gramer R, Boutet A, Lozano AM, [A high-resolution in vivo magnetic resonance imaging atlas of the human hypothalamic region](https://pmc.ncbi.nlm.nih.gov/articles/PMC7492465), Scientific Data 2020; [datele](https://zenodo.org/records/3942115). Deplasați lateral cu cel mult 1-2 mm, ca să se potrivească la peretele ventriculului III; tija hipofizei (Z-Anatomy) este prelungită cu 2,4 mm până la ei | CC BY 4.0 |
| `L` | regiunile hipotalamusului, zona incerta, VPM, aria pretectală, nucleul striei terminale, tractul mamilotalamic, oliva | © 2019 Allen Institute for Brain Science. Ding S-L, Royall JJ, Sunkin SM, Facer BAC, Lesnar P, Bernard A, Ng L, Lein ES (2020), [Allen Human Reference Atlas – 3D, 2020](https://community.brain-map.org/t/allen-human-reference-atlas-3d-2020-new/405), RRID:SCR_017764, v1.0.0; după [Ding și colab. 2016](https://doi.org/10.1002/cne.24080) | CC BY 4.0 pe pagina setului; se citează după regulile Allen Institute |
| `M` | nuclei subcorticali | MASSP 2.0, [Bazin și colab. 2020](https://doi.org/10.7554/eLife.59430) | CC BY 4.0 |
| `D` | nucleii parabrahiali, nucleul tegmental laterodorsal, formația reticulară a mezencefalului și a punții orale | [Harvard Ascending Arousal Network Atlas, versiunea 2.0](https://zenodo.org/records/8161638), Edlow BL, Kinney HC și colab. 2023 | CC0 |
| `E` | nucleii pontini și venele cerebrale profunde | segmentate pentru acest atlas din același creier ex vivo, OpenNeuro ds002179 | CC0 |
| `X` | plexul cervical, nervul frenic, trunchiul vagal anterior, arterele spinale longitudinale | trasee construite pentru acest atlas, după reperele din Z-Anatomy | CC BY-SA 4.0, ca modelul de reper |
| `A`, `B`, `T`, `H` | nuclei talamici, hipocamp și amigdală, limitele trunchiului, chiasma | segmentare FreeSurfer a șablonului ICBM 2009c, prin [TemplateFlow](https://www.templateflow.org) | vezi TemplateFlow, FreeSurfer și nota MNI |
| `C` | numele lobulilor cerebelului, nucleii interpus și fastigial | [SUIT](https://doi.org/10.1016/j.neuroimage.2006.05.056), Diedrichsen și colab. | CC BY-NC 3.0 |
| `F` | căile substanței albe | HCP1065, [Yeh 2022](https://doi.org/10.1038/s41467-022-32595-4), din datele Human Connectome Project | CC BY-SA 4.0 |
| `P` | măduva spinării | [PAM50](https://github.com/spinalcordtoolbox/PAM50), De Leener și colab. 2018 | repository-ul sursă nu are fișier de licență; se citează articolul |
| | grosimea nervilor și arterelor, aria umflăturii lombare a măduvei, lărgimea sacului dural | cifre publicate: Grusauskiene și colab. 2024 (Diagnostics 14:1373), Bae și An 2021 și 2022 (Medicine), Chen și colab. 2018 (Journal of Medical Ultrasound 26:85), Won și colab. 2012 (Muscle & Nerve), Yoon și colab. 2019 (Muscle & Nerve 60:95), Bedewi și colab. 2023 (Medicine), Prabhu și colab. 2025 (F1000Research 13:329), Özdemir și Kavak 2019 (Journal of Otology), Chaves și colab. 2018 (Clinical Anatomy 31:782), Kato și colab. 2012 (European Spine Journal 21:1499), Iwahashi și colab. 2016 (PLoS ONE 11:e0160002), Tubbs și colab. 2007 (Clinical Anatomy 20:624), Baz și colab. 2021 (Medicina 57:832), Rai și colab. 2013 (J NeuroInterventional Surgery 5:597), Victorino și colab. 2025 (Cureus), Spasojević și colab. 2020 (Folia Morphologica 79:2), Joo și colab. 2025 (Korean Journal of Radiology 26:146), Frostell și colab. 2016 (Frontiers in Neurology 7:238) | doar valorile, cu citare |
| `irm-*.webp` | imaginea din secțiuni | OpenNeuro ds002179, adusă în spațiul MNI | CC0 |
| | șablonul comun și segmentările făcute pe el | ICBM 152 Nonlinear 2009c | nota MNI de mai jos |
| `date/molecule/` | receptori, canale, transportori, enzime | [Protein Data Bank](https://www.rcsb.org), Berman și colab. 2000; orientarea în membrană din [OPM](https://opm.phar.umich.edu), Lomize și colab. 2012. Codul PDB este scris în fiecare fișier | CC0 (PDB) |
| `date/em/` | sinapse, neuropil, neuron piramidal, celule gliale și felia de scoarță, din microscopie electronică | setul [H01](https://h01-release.storage.googleapis.com/landing.html), cortex temporal uman, Google și Lichtman Lab (Harvard): Shapson-Coe și colab. 2024, [Science](https://doi.org/10.1126/science.adk4858); simplificate și decupate | CC BY 4.0 |
| `date/morfologii/` | neuroni CA1, spinos mediu, dopaminergic, motoneuron, granular (dințat și cerebelos) | [NeuroMorpho.Org](https://neuromorpho.org) (RRID:SCR_002145), Tecuatl și colab. 2024; articolul original al fiecărei celule este în `manifest.json` | CC BY 4.0 |
| | celula Purkinje umană | Masoli și colab. 2024, prin ModelDB | CC BY-NC-SA 4.0; versiunea simplificată rămâne sub aceeași licență |
| | neuroni piramidali și interneuron uman | Allen Cell Types Database | uz necomercial, cu citare |
| `date/ambient/stele.bin` | stelele din fundal | catalogul XHIP / Hipparcos, prin [d3-celestial](https://github.com/ofrohn/d3-celestial) | BSD 3-Clause, © 2015 Olaf Frohn |
| `date/ambient/muzica.*` | muzica ambientală | compusă și sintetizată pentru acest proiect, fără mostre străine (`construire/ambient/compune.py`) | a proiectului |

Cerebelul și urechea internă au licențe care nu permit folosirea comercială, deci atlasul întreg este pentru uz necomercial. Datele derivate din surse CC BY-SA se distribuie mai departe sub aceeași licență.

## Nota pentru șablonul MNI

> Copyright (C) 1993-2004 Louis Collins, McConnell Brain Imaging Centre, Montreal Neurological Institute, McGill University. Permission to use, copy, modify, and distribute this software and its documentation for any purpose and without fee is hereby granted, provided that the above copyright notice appear in all copies. The authors and McGill University make no representations about the suitability of this software for any purpose. It is provided "as is" without express or implied warranty. The authors are not responsible for any data loss, equipment damage, property loss, or injury to subjects or patients resulting from the use or misuse of this software package.

## Cod

three.js este sub licența MIT (`vendor/LICENSE-three.txt`). Fonturile Alegreya și Alegreya Sans se încarcă de la Google Fonts (SIL Open Font License).
