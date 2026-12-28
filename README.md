# The Peyton Survey: oddities in public space data

The Peyton Survey goes through public space data, from Voyager to Euclid and Roman and the radio sky, and looks for whatever does not fit: stars that change once and never again, galaxies with strange shapes, faint radio light that no list explains, pictures unlike all others. This repository holds the lists, measurements, pictures, papers and programs of each round.

**Every find is a candidate. No professional astronomer has reviewed any of it yet.** The papers are on alphaXiv and have not been peer reviewed.

**Others were first for some of the finds.** Where we know of an earlier report, the columns `listed_before`, `first_report` and `first_report_link` name it. Please cite those people for these objects, not us. We could not read every list, so more may be known.

**Who did what.** Jason Peyton, an amateur astronomer, started the Peyton Survey and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), ran the searches, looked at the pictures, wrote the programs and drafted the texts. If you find a mistake, please write to Jason Peyton, ogiebo@gmail.com (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)).

## The rounds

| Round | Data release | What it covers | Finds | Paper |
| --- | --- | --- | --- | --- |
| The Peyton Survey | 1 | 28 stars that brightened once as if a gravitational lens had passed, 9 stars that dimmed or changed, 30 odd galaxies in the first public Roman pictures, 30 Voyager pictures | Peyton-1 to Peyton-67, pictures P1 to P30 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-unseen-lens-dusty-star-oddities) |
| The Peyton Survey II | 2 | 575 ring-shaped galaxies in Euclid's first data release | Peyton-68 to Peyton-642 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-2-euclid-ring-galaxies) |
| The Peyton Survey III | 3 | Faint, spread-out radio light in the northern sky (LOFAR): 7 threads and shells in our galaxy, 22 radio sources with odd shapes and 8 wide glows from the LOFAR team's list | Peyton-R1 to Peyton-R37 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-3-ugc-3911-lobes-silk-nebula) |
| The Peyton Survey IV | 4 | 504 bent galaxies in Euclid's first data release (hooks, S shapes, corners, loops, bows, fans and chains), and one gravitational arc that others had listed first | Peyton-643 to Peyton-1147 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-4-euclid-bent-galaxies) |
| The Peyton Survey V | 5 | 853 more ring-shaped galaxies in Euclid's first data release, from a second search. Eight of them may be gravitational lenses and are on no list of lenses that we could read | Peyton-1148 to Peyton-2000 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-5-euclid-ring-galaxies) |
| The Peyton Survey VI | 6 | More faint radio light in the northern sky, from smaller patches of the LOFAR team's list: 20 wide glows, most of them dim lobes of radio galaxies, 15 radio galaxies with odd shapes and 5 clouds with steep spectra | Peyton-R38 to Peyton-R77 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-6-dim-lobes-steep-radio-clouds) |
| The Peyton Survey VII | 7 | 1,302 strange galaxies in the first public pictures of the Roman Space Telescope (hooks, corners, S shapes, tails, bows, chains, loops, rings, fans and shells) | Peyton-2001 to Peyton-3302 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-7-roman-strange-galaxies) |
| The Peyton Survey VIII | 8 | 923 strange galaxies in one field in Reticulum that both Roman and Euclid have photographed (hooks, S shapes, corners, tails, chains, loops, bows, fans and rings), five of them arcs beside galaxies | Peyton-3303 to Peyton-4225 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-8-strange-galaxies-reticulum) |
| The Peyton Survey X | 10 | 17 galaxies with faint arcs beside them in the same field in Reticulum. They may be gravitational lenses, 5 stronger and 12 weaker candidates | Peyton-4226 to Peyton-4242 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-10-lens-candidates-reticulum) |
| The Peyton Survey XI | 11 | 271 faint stars that move, and 18 new lights beside galaxies that may be supernovae, from two pictures of the field in Reticulum: Euclid in 2024 and Roman in 2026 | Peyton-4243 to Peyton-4531 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-11-moving-stars-new-lights) |

Data Release 9 is set aside for the next round of radio finds. A number is never reused or changed once it is public. Radio finds have a list of their own, with an R. A find that turns out to be someone else's keeps its row, with the credit.

## Start here

- `peyton_catalog_all.csv`: every find so far, one row each, with position, what it is, how good the evidence is and who had it first. `data_release` says which round it comes from.
- `peyton_pictures.csv`: the Voyager pictures, with spacecraft, date and frame number.
- `data_release_1/` to `data_release_11/`: one folder for each round. Each has its own `README.md`, which explains every table and column, and the paper as a PDF.
- `data_release_2/pictures/` to `data_release_11/pictures/`: one color picture for each of the 575 rings of round II, the 37 radio finds of round III, the 505 finds of round IV, the 853 rings of round V, the 40 radio finds of round VI, the strange galaxies of rounds VII (1,302) and VIII (923), the 17 lens candidates of round X, and the moving stars and new lights of round XI.
- `data_release_5/tables/pictures_ranked.csv.gz`: 155,910 Euclid pictures in the order of their likeness to a ring. Only the best 4,736 have been looked at, so there are more rings to find.
- `data_release_8/tables/ranking.csv.gz`: 165,343 galaxies of round VIII's field in the order of their likeness to earlier finds. Only the best 3,880 have been looked at.
- `data_release_10/tables/ranking.csv.gz`: 40,406 heavy galaxies of the same field in the order in which to look for lenses. 2,379 have been looked at.
- `data_release_11/tables/lights_without_a_home.csv`: 23 new lights without a galaxy nearby, probably made in the telescope. Somebody who knows Roman's camera may be able to tell.
- `data_release_11/tables/slower_stars.csv`: 843 more stars that move, by 25 to 40 thousandths of an arcsecond a year.
- `data_release_3/maps/`: the northern sky in radio light without its compact sources, as a HEALPix map.

## Fifteen to look at first

- **Peyton-1** (Gaia DR4 4379409552792501376) brightened by 35% in September 2017 while Gaia saw its position shift, as a heavy object passing in front would make it do. We estimate 2.0 solar masses for the lens (1.5 to 3.1), at least 0.8 of them dark. This leans on the light of ZTF: without it a second fit gives 3.0 (2.0 to 5.3). J. J. Kim reported the brightening first, and B. Jordan tested the star for a companion. The project Exploring the Universe weighed the lens two days before us, and gets 3.3 solar masses (2.3 to 5.6) with the same assumption and up to 5.4 with others.
- **Peyton-2** (TYC 5360-1167-1) is a star with warm dust that keeps losing part of its light. It dipped in 2001 and 2005, again and again since September 2018, and four times by 9% to 27% since October 2026. Two volunteers of Planet Hunters TESS noted dips in 2021, C. Olafson and Y. Kochenin had it on lists of dimming stars by December 12, 2026, and, as far as we know, J. J. Kim studied it first. The four deep dips began about 13, 26 and 26 days apart. That may be chance. If it is not, the next ones begin around December 28, 2026 and January 10, 2027.
- **Peyton-R30** is a pair of faint radio lobes 42 arcminutes long, wider on the sky than the full Moon. The nearby galaxy UGC 3911 lies close to the center of their light. If it made them, they are 1.5 megaparsecs long. The Murchison Widefield Array sees them too. Their patch is the third largest in the LOFAR team's glow map (Stuardi et al. 2026), but we found no earlier report that says what it is.
- **Peyton-R2** is an arc in Auriga 8 degrees long that shines in radio and in sulfur light, on a circle 10 degrees across. It may be the edge of a very old supernova remnant that is on no list. LOFAR and Westerbork both see it.
- **Peyton-R66** is a radio galaxy with two dim lobes and side wings around a weak core, like a pinwheel. Its light fades fast toward higher frequencies (spectral index −1.79 ± 0.08), a sign of old electrons. We found no measured distance for its galaxy, 2MASX J07205047+2117252. Two estimates from its colors would make it 1.1 to 1.7 megaparsecs long.
- **Peyton-1051** is a galaxy bent into a question mark: a hook of blue light with an orange spot at its lower end, where the dot would be. The paper of round IV shows more of these chance likenesses, among them an S, a V, a T, a heart and an umbrella.
- **Peyton-811** looks like a balloon on a string. It is a galaxy with one long, thin tail, 135 kiloparsecs or about 440,000 light-years from the top to the end of the tail.
- **Peyton-1317** is a thin blue ring around an almost empty middle, with one yellow spot near its lower edge. A galaxy that fell straight through a disk could leave such a ring.
- **Peyton-1323** is a ring of blue knots around two yellow galaxies. It may be a gravitational lens, in which the two galaxies bend the light of another one far behind them. A spectrum would tell.
- **Peyton-2686** may be a gravitational lens that is on none of the lists that we compared. A thin arc, bluer than the galaxy's middle, runs a third of the way around a galaxy whose light left it about six billion years ago. A spectrum of the arc would tell.
- **Peyton-2828** is a galaxy with a long straight tail, seen by Roman, and a second galaxy sits on the tail like a bead on a string.
- **Peyton-3603** is a small spiral in the shape of an S, joined by a bridge of light to a large round galaxy. Roman and Euclid both see it. By estimates from their colors the two are at the same distance, and their light has traveled for almost five billion years.
- **Peyton-3719** is a chain of at least three red galaxies in one strip of faint light. If the estimates of its distance are right, it is about 530,000 light-years long, the longest find of round VIII.
- **Peyton-4233** may be a gravitational lens that is on none of the lists that we compared. Two blue arcs lie on opposite sides of a galaxy, as if its gravity bent the light of another one far behind it. The ring would be almost twice as wide as the galaxy's stars let us expect, and two faint spiral arms could look similar. A spectrum would tell.
- **Peyton-4257** is a faint star that moves half an arcsecond a year. It looks like a very cool, old white dwarf, the cooling core of a dead star, and it may belong to the halo of the Milky Way. An older catalog has its motion, but we found no text that mentions the star. A spectrum would tell.

## Releases

| Release | Date | Changes |
| --- | --- | --- |
| Data Release 11 | December 27, 2026 | First version. `peyton_catalog_all.csv` has its 289 finds too, 4,608 in all |
| Data Release 10 | December 27, 2026 | First version. `peyton_catalog_all.csv` has its 17 finds too, 4,319 in all |
| Data Release 3, version 1.6 | December 27, 2026 | Version 7 of the paper. The light of the 22 odd shapes is measured anew at both frequencies, because we had missed part of it. At 1.4 GHz the old values were 2 to 37 percent too low for the 16 shapes that NVSS shows. Of their spectral indices 14 are flatter now, by up to 0.21. NVSS gives no more than a hint of Peyton-R10 and R12, and we no longer call the spectrum of R12 steep. Three tables and two programs are new. No find, no grade and no size changed |
| Data Release 6, version 1.1 | December 27, 2026 | Version 2 of the paper. D. D. Proctor (2016) had noted the shape of Peyton-R74 before us and is credited now. The light of the odd shapes at 1.4 GHz is too low by 2 to 24 percent, and the paper says why. The lengths of Peyton-R38 are explained. Three small tables are new. No find, no grade and no measured value changed |
| Data Release 8, version 1.1 | December 27, 2026 | Version 2 of the paper. Its first version named a wrong file among the lists of lenses; the real ones had been compared, too. The note on Peyton-3727 names a possible active nucleus. No find and no measurement changed |
| Data Release 7, version 1.1 | December 27, 2026 | Version 2 of the paper. Credit for earlier notes on four finds, Peyton-2111, 2764, 2904 and 3026, so others had 40 of the 1,302 first. No shape and no length changed |
| Data Release 5, version 1.2 | December 27, 2026 | Version 3 of the paper. The redshift of Peyton-1377 comes from a spectrum, and three rings have a name in NED that we had missed |
| Data Release 4, version 1.4 | December 27, 2026 | Version 6 of the paper. Peyton-1057 is the active galaxy IRAS 09244+7405, with a measured redshift. It is 88 kiloparsecs long and not 65 |
| Data Release 2, version 1.5 | December 27, 2026 | Version 7 of the paper. The redshift of Peyton-133 comes from a spectrum. SIMBAD has answered and names no earlier finder whom we had not credited |
| Data Release 1, version 1.4 | December 27, 2026 | Version 5 of the paper. J. J. Kim, too, has weighed the lens of Peyton-1, on December 26, two days after our first version, and is credited for it. No find, no grade and no measurement changed |
| Data Release 1, version 1.3 | December 27, 2026 | Version 4 of the paper. OGLE no longer gives a period for Peyton-32. Small slips in the notes on Peyton-4, 10, 23, 35, 41 and 53 are mended. No find, no grade and no measurement changed |
| Data Release 8 | December 27, 2026 | First version. `peyton_catalog_all.csv` has its 923 finds too, 4,302 in all |
| Data Release 3, version 1.5 | December 26, 2026 | Version 6 of the paper. We have looked at the Canadian survey at 408 MHz. It gives Peyton-R3 and R7 one more weak hint each and changes no grade. Its tables and programs are new. SIMBAD has answered, but only about the exact positions of the 37 finds, and it names no earlier finder whom we had not credited |
| Data Release 7 | December 26, 2026 | First version. `peyton_catalog_all.csv` has its 1,302 finds too, 3,379 in all |
| Data Release 6 | December 26, 2026 | First version. `peyton_catalog_all.csv` has its 40 finds too, 2,077 in all |
| Data Release 5, version 1.1 | December 26, 2026 | Version 2 of the paper. The finds were compared with the list of Simon (2026), too, and none is on it. The tables are unchanged |
| Data Release 1, version 1.2 | December 26, 2026 | Version 3 of the paper. Its abstract names the four people who had Peyton-2 before Kim, and Yuriy Kochenin’s project is credited for the infrared rise of this star, too. Peyton-36 stands in a second list of the same project. Our mass for the lens of Peyton-1 leans on the light of ZTF. New columns in `telescope_ratios.csv` show how the light of neighbors was allowed for in the grades of Peyton-8, 26 and 27. The paper says why Peyton-29 may be an outburst. No find, no grade and no fit changed |
| Data Release 2, version 1.4 | December 26, 2026 | Version 6 of the paper, which joins two texts of that day. It no longer calls our list of rings the first one, because Simon (2026) has a list, too, and says more exactly which lists could not be read. The tables are unchanged |
| Data Release 3, version 1.4 | December 26, 2026 | Version 5 of the paper. Only texts changed, no find and no measurement. Two of the finds in our galaxy do have a measured speed along the line of sight. Five of the wide glows rest on LOFAR, not four. The paper says now that the largest lists of giant radio galaxies hardly cover our wide glows, and it names the finds that the closed table of Lao et al. (2026) could hold |
| Data Release 4, version 1.3 | December 26, 2026 | Version 5 of the paper, which joins two texts of that day. It says more exactly which lists could not be read. The tables are unchanged |
| Data Release 5 | December 26, 2026 | First version. `peyton_catalog_all.csv` has its 853 finds too, 2,037 in all |
| Data Release 2, version 1.3 | December 26, 2026 | Version 4 of the paper. Redshifts from Euclid's own spectra for eleven rings, with the sizes that follow. No ring was added, taken out or measured again |
| Data Release 4, version 1.2 | December 26, 2026 | Version 3 of the paper. Redshifts from Euclid's own spectra for eleven galaxies. Peyton-849 is 71 kiloparsecs long and not 139 |
| Data Release 1, version 1.1 | December 25, 2026 | Version 2 of the paper. Peyton-2: version 1 had set aside real low nights as bad data, so its order of events in 2019, its quiet years and its forecast were wrong. Credit for others at 18 stars; 29 of the 37 stars were on lists of others first, and not 24. One rule for all grades, which changes six. Light of Peyton-2 from TESS and of Peyton-32 from OGLE |
| Data Release 2, version 1.2 | December 25, 2026 | Version 3 of the paper. Credit for volunteers of Space Warps, who had noted eight of the rings, and 19 new redshifts from spectra, 18 of them from DESI. No ring was added, taken out or measured again |
| Data Release 4, version 1.1 | December 25, 2026 | Version 2 of the paper. Credit for four earlier reports, ten new redshifts, and exact lengths for 22 galaxies |
| Data Release 3, version 1.3 | December 25, 2026 | Version 4 of the paper. We found no report of the odd shapes or the wide glows on Zenodo. The paper says now that 19 of the 22 odd shapes, not all of them, had no earlier report of their shape. The catalogs name the LOFAR team's glow map (Stuardi et al. 2026) at Peyton-R30 to R37, and Capetti et al. (2022) at Peyton-R29. No measurement changed |
| Data Release 3, version 1.2 | December 24, 2026 | Version 3 of the paper, and its source in `paper/source`. Peyton-R30 to R37 are no longer called the eight widest glows, because Peyton-R29 and R19 are wider than some of them. The abstract says that nine finds have no known home galaxy and that others had listed the patch of Peyton-R30 and the inner part of Peyton-R33. No number in the tables changed |
| Data Release 3, version 1.1 | December 24, 2026 | Corrections after the second check of the wide glows, and version 2 of the paper. Peyton-R35 is not one giant radio galaxy but several radio galaxies in one glow at an unknown distance. The light of Peyton-R36 is about 600 millijanskys and not 344. UGC 3911 does not lie where the lobes of Peyton-R30 touch. Earlier lists are credited for Peyton-R9, R15 and R29 |
| License note for Data Releases 2 and 4 | December 24, 2026 | The pictures made from Euclid data are for noncommercial use only, as ESA's license asks. The data are unchanged |
| Data Release 4 | December 24, 2026 | First version. `peyton_catalog_all.csv` has its 505 finds too, 1,184 in all |
| Data Release 2, version 1.1 | December 24, 2026 | Credit for seven earlier listings that the first version missed (Peyton-83, 230, 308, 352, 420, 488 and 508), and version 2 of the paper. No ring was added, taken out or measured again |
| Data Release 3 | December 24, 2026 | First version. `peyton_catalog_all.csv` has the 37 radio finds too, 679 in all |
| Data Releases 1 and 2 | December 24, 2026 | First version of both. The caption of picture P1 is corrected; the first paper still has the old wording |

Later rounds will be added here as new folders. Published files are not changed without a note in this table.

## Programs

Each `code/` folder holds the programs as they were run, with a notebook of the search. They need small changes to run elsewhere; the `README.md` of the round says which settings to make. Choices made by eye stand in the notebooks as lists of numbers.

## The five surveys

Jason Peyton's sky surveys are published in the same places: papers on alphaXiv, data [here on GitHub](https://github.com/ogienet), and every find on a wall of [ogiebo.net](https://ogiebo.net).

| Survey | What it looks for | Data | Papers |
| --- | --- | --- | --- |
| Ogiebo Survey | Giant planets that circle close to faint stars | [ogiebo-survey](https://github.com/ogienet/ogiebo-survey) | [I to III](https://www.alphaxiv.org/abs/2612.ogiebo-survey-55-giant-planet-candidates), [IV](https://www.alphaxiv.org/abs/2612.ogiebo-survey-iv-26-giant-planet-candidates), [V](https://www.alphaxiv.org/abs/2612.ogiebo-survey-v-33-giant-planet-candidates) |
| Marion Survey | Small, rocky planets, best of all with mild light | [marion-survey](https://github.com/ogienet/marion-survey) | [I](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates), [II](https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2), [III](https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2), [IV](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited) |
| Peyton Survey | Oddities: stars, galaxies, radio light and spacecraft pictures that fit no pattern | [peyton-survey](https://github.com/ogienet/peyton-survey) | [I](https://www.alphaxiv.org/abs/2612.peyton-survey-unseen-lens-dusty-star-oddities), [II](https://www.alphaxiv.org/abs/2612.peyton-survey-2-euclid-ring-galaxies), [III](https://www.alphaxiv.org/abs/2612.peyton-survey-3-ugc-3911-lobes-silk-nebula), [IV](https://www.alphaxiv.org/abs/2612.peyton-survey-4-euclid-bent-galaxies), [V](https://www.alphaxiv.org/abs/2612.peyton-survey-5-euclid-ring-galaxies), [VI](https://www.alphaxiv.org/abs/2612.peyton-survey-6-dim-lobes-steep-radio-clouds), [VII](https://www.alphaxiv.org/abs/2612.peyton-survey-7-roman-strange-galaxies), [VIII](https://www.alphaxiv.org/abs/2612.peyton-survey-8-strange-galaxies-reticulum), [X](https://www.alphaxiv.org/abs/2612.peyton-survey-10-lens-candidates-reticulum), [XI](https://www.alphaxiv.org/abs/2612.peyton-survey-11-moving-stars-new-lights) |
| Maxwell Survey | Planets about as small as Earth, in the light of the first Kepler field | [maxwell-survey](https://github.com/ogienet/maxwell-survey) | [I](https://www.alphaxiv.org/abs/2612.maxwell-survey-i-small-planets-kepler-orange-dwarfs) |
| Clofine Survey | Things close to home: lost asteroids of NASA's impact-risk list in old pictures, and faint glows of gas near hot stars | [clofine-survey](https://github.com/ogienet/clofine-survey) | [I](https://www.alphaxiv.org/abs/2612.clofine-survey-i-lost-asteroids-impact-risk-list), [Nebula Survey I](https://www.alphaxiv.org/abs/2612.clofine-nebula-survey-i-oxygen-glows-trail-gd-300) |

**To cite a find,** give its number and the paper that lists it. `CITATION.cff` has the details, and GitHub shows them under "Cite this repository".

## Sources

ESA Gaia DR4; ZTF, NEOWISE, WISE, 2MASS and the unTimely catalog through IRSA; ASAS-SN; ASAS-3; TESS through the Mikulski Archive for Space Telescopes; OGLE; ATLAS (Peyton-1 only, from J. J. Kim, [doi:10.5281/zenodo.25308510](https://doi.org/10.5281/zenodo.25308510), CC BY 4.0); the Fermi Science Support Center; the Roman archive at the Space Telescope Science Institute; the Voyager pictures of the Planetary Data System's Ring-Moon Systems Node; Euclid Data Release 1 through the NASA/IPAC Infrared Science Archive, and its spectra through the Euclid archive of ESA; the NASA/IPAC Extragalactic Database; DESI Data Release 1 through the Astro Data Lab of NSF NOIRLab. For the radio sky: LoTSS Data Release 3 of the LOFAR surveys collaboration ([doi:10.25606/SURF.LoTSS-DR3](https://doi.org/10.25606/SURF.LoTSS-DR3)), the Northern Sky Narrowband Survey of Stefan Ziegenbalg, WENSS, GLEAM, TGSS, RACS, NVSS, the Canadian Galactic Plane Survey, HI4PI, GALEX, ROSAT, the Legacy Surveys and Pan-STARRS1.

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the lists, fits, figures, texts and programs. You may use and share them if you credit the Peyton Survey (Jason Peyton) and link to the paper. The measurements and pictures come from public archives, which ask for their own credit: Euclid pictures ESA/Euclid/Euclid Consortium/NASA, Roman pictures NASA, STScI, Caltech/IPAC, Voyager pictures NASA/JPL.

The color pictures of Euclid galaxies (`data_release_2/pictures`, `data_release_4/pictures`, `data_release_5/pictures`, `data_release_8/pictures`, `data_release_10/pictures`, `data_release_11/pictures`, and the figures and paper pages that show them) are made, those of releases 8, 10 and 11 in part, from Euclid Data Release 1, which ESA licenses under [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/). They are free for noncommercial use with the credit "Data from ESA Euclid/Euclid Consortium/NASA/DR1-2026" ([doi:10.57780/esa-d079c51](https://doi.org/10.57780/esa-d079c51)). Before any commercial use, please ask ESA.

In `data_release_3` and `data_release_6`, everything that shows LOFAR's radio light (the map, the pictures and parts of the figures) is under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), like the maps it is made from, and the pictures of glowing oxygen, sulfur and hydrogen are under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The `LICENSE.txt` in each folder has the details.
