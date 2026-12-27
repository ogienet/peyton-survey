# Abstract

We report 40 finds from a search among the middle-sized patches of faint, spread-out radio light in the LOFAR Two-metre Sky Survey (LoTSS), whose third data release maps 88% of the northern sky at 144 MHz. The third paper of the Peyton Survey went through the 257 largest patches of a glow map that the LOFAR team published. This one goes through the next 762, which cover 20 to 50 square arcminutes each.

Peyton-R38 may be part of the longest source that we found. It is an oval cloud 8 arcminutes long beside the giant radio galaxy B2 1736+37B. It lies 11.5 arcminutes south of that galaxy's core, close to the line of its jets, and we found no likely home galaxy for it in the cloud itself. LOFAR shows it, and so do three other radio telescopes, at 6.8 sigma or more. It is probably an older lobe of B2 1736+37B, which would then be 3.1 to 3.2 megaparsecs long and not 1.2. The LOFAR team had noticed this before us, as it had Peyton-R41. Lines in the source files of Oei et al. (2023), which the paper itself does not show, call the galaxy a candidate of 5.6 megaparsecs with a second lobe in the north, barely or not detected. Spectra suggest that this northern patch belongs to a nearer group of galaxies.

Of the other 19 wide glows, 13 are probably dim lobes, wings or bands of single galaxies, and six are glows around single galaxies or in and beside groups of galaxies. The remaining 20 finds are radio sources with odd shapes or steep spectra. Five of them hold light that fades fast toward higher frequencies, with spectral indices of about −1.4 or steeper by our fits. That is a sign of old electrons. In all, 18 finds are radio galaxies longer than 0.7 megaparsecs if their likely homes and distances are the right ones. B2 1736+37B itself is in published lists of giant radio galaxies, another one is in a list of candidates (Proctor 2016), and the other 16 are in none that we could check. The largest of these lists hardly covers the sky around most of them, though. Spectra from the Dark Energy Spectroscopic Instrument (DESI) give the first measured redshifts of two of them and correct that of a third.

A second check with programs of its own measured all finds again without knowing our values. For the light of every find at 144 MHz it now agrees with ours within 15 percent. It also showed us five mistakes, which we corrected. All finds are candidates. An AI model ran the search and drafted this paper, and no professional astronomer has reviewed it yet.

# 1. Introduction

Radio galaxies shoot jets of fast electrons into space, and the jets end in lobes that shine in radio light. When the jets stop, the lobes fade. The high frequencies go first, because the fastest electrons lose their energy first. So a map at a low frequency, such as the 144 MHz of LOFAR, still shows lobes that other telescopes have lost. Such old light is dim and wide, and lists of compact sources miss it easily.

The LOFAR team used a neural network to mark the spread-out light in the third data release of LoTSS (Stuardi et al. 2026). They made this glow map in the course of a search for galaxy clusters. It holds 149,943 patches and does not say what each of them is.

The Peyton Survey looks in public archives for whatever does not fit. Its third paper (Peyton 2026c) reported 37 radio finds, Peyton-R1 to R37. Eight of them came from the largest patches of the glow map. This paper describes the sixth round, Data Release 6, and takes the next step down in size. Its finds are Peyton-R38 to R77. As before, the search is not complete in any sense. Its result is a list of things that deserve a second look.

# 2. Data

| Data set | What we used |
|:-----------------------------------|:-------------------------------------------------------------------------|
| LoTSS DR3, 144 MHz (Shimwell et al. 2026) | Maps with beams of 20 and 6 arcseconds (9 at low declinations) |
| Map of faint glow (Stuardi et al. 2026) | The 762 patches of 20 to 50 square arcminutes and, beside listed giants, those of 2.5 or more |
| GLEAM, 200 MHz (Hurley-Walker et al. 2017) | Murchison Widefield Array: wide glows and steep clouds south of declination +28, without Peyton-R41 and R67 |
| WENSS, 325 MHz (Rengelink et al. 1997) | Westerbork telescope: wide glows and steep clouds north of declination +30, and Peyton-R70 |
| RACS, 888 MHz (McConnell et al. 2020; Hale et al. 2021) | ASKAP: wide glows and steep clouds south of declination +40 |
| NVSS, 1.4 GHz (Condon et al. 1998) | Very Large Array: all finds |
| DESI DR1 (DESI Collaboration 2025), SDSS DR17 (Abdurro'uf et al. 2022) | Redshifts of the home galaxies and their neighbors, read through the viewer of the Legacy Surveys |
| Legacy Surveys (Dey et al. 2019), Pan-STARRS1 (Chambers et al. 2016) | Pictures in visible light |
| ROSAT (Voges et al. 1999) | X-rays from the hot gas of groups and clusters |
| Lists of known objects | Supernova remnants (Green 2019, 2024), nearby galaxies (HyperLEDA; Paturel et al. 2003), galaxy clusters (Wen & Han 2024; Stuardi et al. 2026), giant radio galaxies (Oei et al. 2023; Mostert et al. 2024; Manik et al. 2026), giant radio sources and candidates from NVSS (Proctor 2016), bent and complex radio sources (Proctor 2011; Bhukta et al. 2022; Alam et al. 2025; Bera et al. 2025; Horton et al. 2025; Lao et al. 2025), the Radio Galaxy Zoo (Wong et al. 2025) and the NASA/IPAC Extragalactic Database (NED) |

Table: **Table 1.** Data sets. All of them are public.

# 3. How we searched and measured

**Choosing.** The glow map has 762 patches of 20 to 50 square arcminutes. About 200 of them we set aside, because the lists in Table 1 explain them: a giant radio galaxy, the middle of a galaxy cluster, a supernova remnant or a strong source beside them. We looked at the others by eye, in LOFAR's maps and in visible light, and took a closer look at the 73 strangest. Eighteen of these turned out to be known or ordinary, and we measured 55. A search for papers then showed that others had reported three of the 55, and a later look added a fourth (Section 9). We also dropped ten radio galaxies that are ordinary or well listed, and one pair of patches that may not belong together. This leaves 40.

**Measuring the wide glows.** As in the third paper, we cut the unrelated compact sources out of LOFAR's 20 arcsecond map, smoothed the rest to 60 arcseconds and drew an outline at three times the scatter. The size is the longest extent of this outline, and the light is what lies inside it. Table 2 gives this light with the core and the jets of the home galaxy and without them.

**Measuring the odd shapes.** We added up the light of the 20 arcsecond map in the area that stands out from the noise, without unrelated sources, and the NVSS light in the same area. The spectral index is the slope between 144 MHz and 1.4 GHz, and its error allows for 10 percent in LOFAR's light. Ordinary radio galaxies have about −0.7. One thing we did not correct for: the areas were drawn on LOFAR's 20 arcsecond map, and NVSS, with its beam of 45 arcseconds, puts some of a source's light outside them. When we smear LOFAR's pictures to that beam, it is 12 to 24 percent for Peyton-R58, R59 and R64, which are thin, and 2 to 8 percent for the others. The light at 1.4 GHz in Table 3 is too low by that much, and the index too steep by 0.06 to 0.12 for these three and by 0.01 to 0.04 for the others. Only Peyton-R66, whose light there comes from a fit, is not affected.

**Other telescopes.** To test a wide glow or a steep cloud in another survey we took out the core of the home galaxy too, smeared LOFAR's picture of the rest to that survey's beam and fitted it to the other map, from which we had taken the compact sources. The scatter comes from 200 copies of the picture that we moved and turned to other places in the field. The sigma in this paper is the fitted light divided by that scatter. The maps of RACS are not equally sharp everywhere. We took their sharpness from single sources in each field, whose light the survey's own list gives (Hale et al. 2021) or, north of declination +30, LoTSS and NVSS together. In Peyton-R67 to R70 a bright part and dim light lie side by side. There we split LOFAR's picture into the two and fitted both at once.

**Distances.** Most redshifts come from NED. At the places of all homes we also looked for spectra from DESI and SDSS. For Peyton-R40 and R59 DESI gives the first measured redshifts. For Peyton-R41 NED lists 0.034 to 0.036, but DESI's spectrum shows 0.0538 without a quality warning. At eleven other homes and in the cluster around Peyton-R65 the spectra agree with NED. The lengths of Peyton-R39, R42, R47, R51, R58 and R61 rest on redshifts that others estimated from the colors of the galaxies. A length is the size on the sky at the distance of the home, for a Hubble constant of 70 kilometers per second per megaparsec and a matter density of 0.3. Real lengths are larger if a source is tilted. We count a find as a giant radio galaxy if a single galaxy is its likely home and it is longer than 0.7 megaparsecs. Peyton-R52, R53 and R65 are as long, but we cannot name a single galaxy that made them, so they are not among the 18. Neither is Peyton-R66, because it has no reliable redshift (Section 8). Peyton-R47, R63 and R64 pass the limit only just, with 0.72 to 0.75 megaparsecs, and with the sizes of the second check R63 and R64 would miss it.

**Earlier reports.** We compared the places of all finds with the lists in Table 1, for the giants out to their full length, and with twelve more lists of giant, bent and extended radio sources in the VizieR service. We also searched the text of 1,090 papers on radio galaxies, galaxy clusters and LOFAR for their places and names, for most of them in the source files on arXiv. In this way we learned that the LOFAR team had seen Peyton-R38 and R41 before us (Sections 4 and 5), and that Proctor (2011) had noted the bent middles of Peyton-R72 and R75. The coverage server of the CDS, the data center in Strasbourg, which knows every table of VizieR, led to no further report, and neither did a search for their coordinate names in the full texts that OpenAlex knows. On Zenodo 46 searches led to 776 deposits, and we looked through 288 of their files, those up to 25 megabytes and at most 14 of each deposit. The homes of Peyton-R60, R72, R75 and R77 are there in lists of radio galaxies or blazars, but nothing describes one of our shapes or glows. The cores or other parts of eight finds (Peyton-R41, R44, R48, R58, R62, R65, R66 and R67) are in the list of complex radio sources of Alam et al. (2025). None of the finds is among the 2,628 entries that SkyDex, an open index of space finds, had on December 25, 2026. Our programs read Green's list of remnants in its edition of 2019. None of the 762 patches lies within 1.5 degrees of one of the 21 remnants that the edition of 2024 added.

**Blind check.** Another instance of the model looked at 80 pictures that did not say what they show: the 52 places on our list at that time and 28 empty places, half of them beside strong sources. It scored each from 0 to 100 for how sure it was that the picture holds a real, spread-out source. The 40 finds got 92 to 99. Of the empty places 25 got 33 or less, and three, all beside strong sources, got 60, 64 and 81. So these finds stand out clearly in LOFAR's map. That alone does not prove that they are real, because the ripples of a strong source can look like a glow.

**Second check.** Two more instances measured the 52 places with programs of their own. They got only positions, no names and none of our values. For the 40 finds their light at 144 MHz is 0.91 to 1.15 times ours, with a median of 1.02, and their sizes are 0.82 to 1.15 times ours. That is after we had corrected five mistakes that the comparison brought to light:

- A limit in our program had cut off the outlines of several wide glows, above all Peyton-R43, R53 and R55.
- We had counted a bright background source between the lobes of Peyton-R62.
- We had left out the bright head of Peyton-R72.
- We had taken a nearer galaxy, which stands in front of a jet, for the home of Peyton-R60.
- We had listed Peyton-R38 as a glow without a home.

In NVSS the second check sees less of some glows than we do. Three that our fits put above 3 sigma stay below it: 12 ± 4 millijanskys for Peyton-R42, 10 ± 4 for R44 and 7 ± 4 for R52, where our fits give 15.5 ± 3.4, 13.8 ± 4.1 and 12.6 ± 3.9. GLEAM sees R42, too, and WENSS sees R52. For R44 no other survey settles it, so its grade, strong, rests on our own fit. At 16 of the 20 odd shapes and steep clouds the second check finds more light in NVSS than we do, because it corrected for the light outside its areas.

**Evidence grades.** The grade says how sure we are that the light and its shape are real. It does not say what the thing is. Strong means that a second telescope confirms it (at 3 sigma or more for the wide glows) or, for the odd shapes, that it stands far above the noise. Fair means that it is probably real but that the second telescope is weak or missing.

# 4. Peyton-R38, a probable far lobe of B2 1736+37B

**What we see.** B2 1736+37B is a known giant radio galaxy. Two lobes and a bright core stand in a line from north to south that is 7.3 arcminutes long (Dabhade et al. 2020; Mostert et al. 2024). The home is 2MASX J17382091+3733336, at redshift 0.1562. South of it LOFAR shows a dim oval cloud, 8.4 arcminutes long and 5 wide on the smoothed map (Figure 1a). The double looks longer on that map, 9.5 arcminutes, and the cloud begins 2 arcminutes beyond its southern end. Its middle lies 11.5 arcminutes from the core, 6 degrees off the line of the inner double.

The cloud shines with 173 millijanskys at 144 MHz. Westerbork sees it with 67 ± 10 millijanskys at 325 MHz (6.8 sigma), ASKAP with 36 ± 4 at 888 MHz (9.6 sigma) and the Very Large Array with 28 ± 4 at 1.4 GHz (7.9 sigma). None of the 200 copies is as high in any of the three. From LOFAR to these surveys the spectrum has slopes between −0.8 and −1.2. The one to 1.4 GHz, −0.8, is close to that of ordinary radio galaxies. So the spectrum does not show that the light is old.

![**Figure 1.** Peyton-R38 and B2 1736+37B. a: LOFAR at 144 MHz, without unrelated compact sources and smoothed to 60 arcseconds. The white outline marks three times the scatter, and the cross the core. The even dark patch northwest of the double is where a strong source was cut out. b: The inner double in LOFAR's sharp map. c and d: The far lobe and the northern patch in visible light (Legacy Surveys / D. Lang, Perimeter Institute) with LOFAR's contours. Blue squares are galaxies with DESI redshifts of 0.152 to 0.160, as B2 1736+37B has, and green circles those with 0.132 to 0.139. e: The spectrum of the far lobe. North is up and east is left.](figures/fig1_b2.jpg){width=100%}

**Why it probably belongs to B2 1736+37B.** We found no likely home in the cloud. DESI has measured 25 galaxies within 5 arcminutes of its middle. Three of them have faint radio cores of 0.7 to 1.1 millijanskys, but they stand 2.7 to 3.5 arcminutes from the middle, at redshifts of 0.31 to 1.01. A faint galaxy close to the middle has an estimated redshift of about 1.3, at which the cloud would be 4 megaparsecs long. One galaxy at the distance of B2 1736+37B stands in the cloud, 2.3 arcminutes north of the middle (Figure 1c). It is 1.2 magnitudes fainter than the home of the giant and shows no radio core above 0.3 millijanskys. We cannot rule it out, but the cloud would then be 1.4 megaparsecs long and would have neither a core nor a partner.

The place speaks for B2 1736+37B, but not strongly. We drew 200,000 random places in the area of the survey. About 1 in 3,000 of them lies as close to a listed giant of 7 arcminutes or more and as near its axis, if the axes point at random. We went through 762 patches, though, so chance would put 0.24 of them at such a place. It counts more that the cloud has no home of its own. Of the 52 places on our list only three have no candidate for one: this cloud, Peyton-R52 and a pair of patches that we left out (Section 9).

With the cloud the source measures 20 arcminutes from end to end on the smoothed map, or 3.2 megaparsecs. With the least smoothing it is 19.4 arcminutes, or 3.1 megaparsecs. The inner double alone comes to 1.2, if we take its 7.3 arcminutes from the sharp map. Andernach & Brüggen (2025) list 143 radio galaxies longer than 3 megaparsecs, and B2 1736+37B is not among them. It would be a galaxy whose jets stopped and started again. The first jets made the far lobe, and the second pair feeds the bright inner double. Dabhade et al. (2025) list 111 giants of this kind, up to 3.3 megaparsecs long.

**The other side.** Jets come in pairs, so one would expect a second far lobe in the north. There is a patch 18 arcminutes north of the core and nearly in line. It is much fainter, with 17 to 26 millijanskys, depending on where we draw its edge, and 46 ± 7 in the second check. NVSS sees it at 3.2 sigma, WENSS and RACS at about 1.5. But a group of galaxies at redshift 0.135 stands in it. Seven of its galaxies have spectra, and three of these lie within 1.5 arcminutes of the brightest spot. So the patch is probably the light of that group and lies in front of B2 1736+37B. If it were the second lobe after all, the whole would be 36 arcminutes or 5.8 megaparsecs long, close to the longest radio galaxies on record (Oei et al. 2024). We do not claim this.

**Who saw it first.** The LOFAR team had noticed the source before us. The source files of Oei et al. (2023) on arXiv hold lines that the authors had switched off, so the paper does not show them. They describe 2MASX J17382091+3733336 as a candidate of 34 arcminutes and 5.6 megaparsecs, and as a possible galaxy with two pairs of lobes. For them the southern lobe surely belongs to this galaxy, while the northern one is barely or not detected. We came upon these lines only after we had measured and named the source. What we add is its light in four surveys, the odds of a chance place, and the group of galaxies in the northern patch.

**A search for more.** Other listed giants could have far lobes that nobody has noticed. For all 10,913 of them that are 1.5 arcminutes long or longer we looked for two unexplained patches of the glow map, of 2.5 square arcminutes or more, beyond their ends and on opposite sides. Twenty giants have such a pair. When we shift the giants to other places it is 29 on average, so chance alone explains the number. We looked at all twenty. In the largest pair one patch is a lobe of the giant itself, J175841.29+415638.0 (Section 9). B2 1736+37B has the second largest, and none of the others looks like a pair of far lobes.

# 5. Dim lobes, wings and bands: Peyton-R39 to R51

Table 2 and Figure 2 show the wide glows. In these thirteen a single galaxy is the likely home.

**Two sources near 2 megaparsecs.** Peyton-R39 consists of two long lobes in one line, 23 arcminutes from end to end, with a faint galaxy between them that has a weak radio core. NVSS sees the lobes at 8.9 sigma. Peyton-R40 has two wide lobes on either side of a galaxy in a group, at redshift 0.1157 from DESI. It is 15.6 arcminutes or 1.96 megaparsecs long. A strong source of 0.9 janskys stands on its northern lobe, and we cut it out. Westerbork gives a hint of the lobes (2.6 sigma).

**A bright core with dim lobes.** The core and the inner jets of Peyton-R41 hold 64 of its 213 millijanskys. The rest is spread over two lobes 18 arcminutes from end to end. With DESI's redshift the source is 1.13 megaparsecs long. The LOFAR team had seen it before us: a draft table in the source files of Oei et al. (2023), which the paper itself does not show, has it with 0.75 megaparsecs at the older redshift.

**Lobes, wings and plumes.** Peyton-R42, R45, R47, R48 and R49 have a radio core, weak in the first three, with lobes, wings or plumes on both sides. In Peyton-R42 the northwestern lobe has a short wing. Peyton-R45 is the nearby galaxy NGC 2303, at redshift 0.0197, with two wide wings. Westerbork sees them at 3.2 sigma and NVSS does not, so their spectrum is probably steep. In Peyton-R49 both plumes bend to the south. Peyton-R46 is a pair of round patches with a galaxy between them. Peyton-R51 is a broad glow with several short arms and no core. The galaxy at its brightest part has an estimated redshift of 0.077, and two galaxies 4 and 6 arcminutes away have measured ones of 0.083.

**Homes off the middle.** Peyton-R43 is a band 17 arcminutes or 1.0 megaparsecs long that bends into an S. The likely home, a giant elliptical galaxy, stands beside its brightest part, near the northwestern end. Peyton-R44 is a cloud 12 arcminutes long with UGC 2506 at its western side. The galaxy has a core and a short jet. Peyton-R50 is a wide band 9.7 arcminutes or 1.1 megaparsecs long. The core of its likely home stands closer to the southwestern end.

![**Figure 2.** The other 19 wide glows at 144 MHz, without unrelated compact sources and smoothed to 60 arcseconds. White outlines mark three times the scatter. Green circles mark the likely home galaxies, two candidates in Peyton-R55. North is up and east is left. Each map has a brightness scale of its own.](figures/fig2_wide.jpg){width=100%}

| Find | Likely home galaxy | Redshift | Middle | Glow | Whole | Size | Length | Other telescopes | Evidence |
|:---|:----------------------|:--------|:--------|-----:|--------:|-----:|-------:|:----------------------|:--------|
| R38 | B2 1736+37B | 0.1562 | 264.620 +37.370 | 173 | 171–173 | 20.0 | 3.25 | WENSS 6.8σ, RACS 9.6σ, NVSS 7.9σ | strong |
| R39 | WISEA J051620.03+673421.3 | 0.072* | 79.021 +67.572 | 224 | 226 | 22.9 | 1.89 | WENSS 5.3σ, NVSS 8.9σ | strong |
| R40 | WISEA J083704.22+730243.7 | 0.1157 | 129.280 +73.033 | 118 | 124–128 | 15.6 | 1.96 | WENSS 2.6σ, NVSS 0.4σ | fair |
| R41 | WISEA J233734.58+193209.6 | 0.0538 | 354.385 +19.537 | 148 | 213–217 | 18.1 | 1.13 | RACS 6.6σ, NVSS 8.0σ | strong |
| R42 | WISEA J073137.59+050557.5 | 0.0752* | 112.902 +5.112 | 126 | 133–135 | 11.2 | 0.96 | GLEAM 3.6σ, RACS 1.6σ, NVSS 4.6σ | strong |
| R43 | WISEA J102855.54+734913.1 | 0.0512 | 157.387 +73.790 | 122 | 129–130 | 16.6 | 1.00 | WENSS −1.3σ, NVSS 0.4σ | fair |
| R44 | UGC 2506 | 0.0365 | 45.907 +27.675 | 150 | 159 | 11.7 | 0.51 | GLEAM 2.2σ, RACS 0.1σ, NVSS 3.4σ | strong |
| R45 | NGC 2303 | 0.0197 | 104.072 +45.489 | 148 | 150–155 | 11.9 | 0.28 | WENSS 3.2σ, NVSS −0.3σ | strong |
| R46 | WISEA J181125.52+492449.9 | 0.0528 | 272.854 +49.407 | 83 | 83–85 | 6.5 | 0.40 | WENSS 3.9σ, NVSS 9.4σ | strong |
| R47 | WISEA J023052.55+413059.7 | 0.0741* | 37.705 +41.515 | 68 | 78–81 | 8.6 | 0.72 | WENSS 3.3σ, NVSS 0.8σ | strong |
| R48 | WISEA J100113.74+115012.7 | 0.0777 | 150.307 +11.836 | 84 | 123–124 | 9.2 | 0.81 | GLEAM 1.3σ, RACS 2.3σ, NVSS 3.2σ | strong |
| R49 | CGCG 411-006 | 0.0363 | 18.185 +8.715 | 95 | 152–168 | 8.4 | 0.37 | GLEAM 2.2σ, RACS 0.0σ, NVSS 4.2σ | strong |
| R50 | WISEA J073306.38+235628.6 | 0.0989 | 113.282 +23.946 | 200 | 231 | 9.7 | 1.07 | GLEAM 4.0σ, RACS 1.6σ, NVSS 2.0σ | strong |
| R51 | WISEA J183851.39+653809.5 | 0.0768* | 279.694 +65.636 | 244 | 244–251 | 9.2 | 0.81 | WENSS 6.4σ, NVSS 4.3σ | strong |
| R52 | (a group beside it) | (0.092) | 287.272 +71.255 | 178 | 176–178 | 13.8 | (1.42) | WENSS 3.2σ, NVSS 3.3σ | strong |
| R53 | CGCG 150-007 | 0.0512 | 129.377 +28.244 | 156 | 157–178 | 14.3 | 0.86 | RACS 1.4σ, NVSS 2.8σ | fair |
| R54 | WISEA J132440.06+323347.5 | 0.0394 | 201.149 +32.564 | 142 | 138–142 | 10.3 | 0.48 | WENSS 2.5σ, RACS −0.4σ, NVSS 0.7σ | fair |
| R55 | WISEA J102610.98+192801.4 | 0.0422 | 156.549 +19.461 | 115 | 114–116 | 9.8 | 0.49 | GLEAM 2.0σ, RACS −0.2σ, NVSS 1.5σ | fair |
| R56 | UGC 1142 | 0.0338 | 24.078 +47.390 | 98 | 98–113 | 10.9 | 0.44 | WENSS 1.6σ, NVSS 0.7σ | fair |
| R57 | WISEA J111615.15+325527.6 | 0.0344 | 169.056 +32.927 | 90 | 90 | 8.0 | 0.33 | WENSS 1.3σ, RACS 0.4σ, NVSS 0.1σ | fair |

Table: **Table 2.** The 20 wide glows. An asterisk marks redshifts that others estimated from colors. The middle is that of the light, right ascension and declination in degrees. Glow and whole are the light at 144 MHz in millijanskys, without and with the core and the jets of the home galaxy. For the whole the two numbers are our value and that of the second check, the smaller one first. The size is in arcminutes and the length in megaparsecs. For Peyton-R38 light and middle are those of the far lobe, and size and length include the inner double. For Peyton-R52 redshift and length are those that hold if it belongs to the group beside it, and for Peyton-R53 the size covers both glows. The galaxies named for Peyton-R53 and R54 are the brightest ones there, and another one could be the home. For Peyton-R55 the second check took the other candidate of Figure 2.

# 6. Glows around galaxies and groups: Peyton-R52 to R57

**A cloud beside a group.** Peyton-R52 is 14 arcminutes long, with a sharp northeastern side and a thin tail at its southeastern end. It has no core and no likely home. Thirteen galaxies with spectra around redshift 0.092 stand near it, most of them along its sharp side and beyond (Figure 4). At their distance the cloud is 1.4 megaparsecs long. It could be a lobe that lost its galaxy, or old light that a shock front in the gas of the group lit up again. WENSS and NVSS see it at 3.2 and 3.3 sigma.

**Glows in groups.** Peyton-R53 is a pair of glows, one large and one small, in the group of CGCG 150-007. Peyton-R54 is a round glow over a small group of disturbed galaxies, and any of them could have made it. Peyton-R55 lies in a group in which one galaxy trails a long tail of stars, the sign of a close passage. Two of the galaxies have weak radio cores.

**Hazes around single galaxies.** Peyton-R56 is a very dim haze around UGC 1142. Peyton-R57 surrounds a bright galaxy without a radio core. No other telescope confirms these two yet.

# 7. Odd radio galaxies: Peyton-R58 to R64 and R70 to R77

**Seven long ones.** The first seven are longer than 0.7 megaparsecs, so they count as giants. So does Peyton-R72, further down. None of the eight is in the lists of known giants that we could check, and one, Peyton-R60, is in a list of candidates. Peyton-R58 is a thin, weak double in a stretched S. If the redshift from its colors is right, it is 2.3 megaparsecs long. Peyton-R59 has a straight jet between two wide lobes. DESI puts its home at 0.1422 and shows 15 neighbors at the same distance, so it is a giant of 1.3 megaparsecs in a group or small cluster. Wen & Han (2024) list a cluster around this galaxy, and around the homes of Peyton-R43, R58, R63 and R68. Peyton-R60 is CGCG 033-040, whose bright middle is a known radio galaxy (Capetti et al. 2017). It has one bright, hooked lobe and one that fades into a dim cloud. The nearer galaxy CGCG 033-038 stands in front of its southwestern jet. Proctor (2016) has it, from NVSS pictures, in a list of giant sources and candidates, as a possible bent source of 8 arcminutes. LOFAR shows 14, or 0.99 megaparsecs. In Peyton-R61, the strong source 4C +38.52, two dim arms leave the bright double on the same side. The lobes of Peyton-R62 open like a V, and the two jets of Peyton-R63 bend into an arch. Peyton-R64 is a thin tail with gentle bends.

**Striking shapes.** Others had listed five of the last eight as bent or odd, and we keep them as curiosities, because LOFAR shows their shapes much better (Figure 3 and Table 3). Peyton-R70 has two long tails that start at the short, bright jets of IC 257. The jets have an ordinary slope of −0.74 ± 0.04. NVSS does not show the tails, so they must be steeper than −0.9. Its map even dips below zero there. So the 34 millijanskys of the whole in Table 3 are too few, because our fit gives the jets alone 60. With 60 the index is −0.90 and not −1.15. The 47 of the second check are too few as well. ROSAT sees X-rays there (6.2 sigma, though 4 of 300 other circles are as high). The lobes of Peyton-R71 bend toward each other until they form a ring on the sky. Proctor (2016) lists it as a source with wide-angle tails. In Peyton-R72, which is 0.91 megaparsecs long, a streaked tail spreads behind a bright, bent core, and a thin arm points the other way. Its bent jets are in the lists of Proctor (2011), Liu et al. (2019), Bhukta et al. (2022), Horton et al. (2025) and Lao et al. (2025). A jet of Peyton-R73 folds back on itself, which Proctor (2016) had noted as a hook. Peyton-R74 is IC 5180, whose jets bend into a long S. Proctor (2016) lists it with 12 arcminutes and had noted that it may be W-, S- or Z-shaped. Capetti et al. (2022) had found the two dim lobes at its ends with LOFAR and give a size of 580 arcseconds, or 9.7 arcminutes. We see 14. Peyton-R75 bends sharply twice and trails off in a winding tail 8 arcminutes long. Proctor (2011) had marked its bright middle as perhaps S- or Z-shaped, Horton et al. (2025) list it with wings, and Bera et al. (2025) as Z-shaped. Peyton-R76 is a nearly straight band 13 arcminutes long and very thin.

**A blazar with a halo.** Peyton-R77 is I Zw 187, a blazar, which means that one of its jets points almost straight at us. LOFAR shows a haze of about 320 millijanskys around it, 6.3 arcminutes or 0.4 megaparsecs wide. Giroletti et al. (2004) had seen the inner part of it. If blazars are ordinary radio galaxies seen from the end, they should have such halos, which are their lobes seen end on.

![**Figure 3.** The 20 odd shapes and steep clouds of Table 3 in LOFAR's maps at 144 MHz, with a beam of 20 arcseconds. Green circles mark the likely home galaxies, two candidates in Peyton-R67 and R69 and none in R65. North is up and east is left. Each map has a brightness scale of its own.](figures/fig3_shapes.jpg){width=100%}

| Find | What it looks like | R.A. | Dec. | 144 MHz | 1.4 GHz | Spectral index | Size | Redshift | Length |
|:----|:------------------------------|:--------|:--------|---------:|--------------:|--------------:|-----:|---------:|--------:|
| R58 | Thin double in a stretched S | 315.831 | +14.312 | 122 | 23.2 ± 2.8 | −0.73 ± 0.07 | 12.0 | 0.191* | 2,290 |
| R59 | Straight jet, two wide lobes | 100.297 | +66.233 | 142 | 28.2 ± 3.0 | −0.71 ± 0.06 | 8.7 | 0.1422 | 1,300 |
| R60 | One bright end, one dim cloud | 135.076 | +7.760 | 690 | 243.8 ± 4.5 | −0.46 ± 0.04 | 14.2 | 0.0606 | 990 |
| R61 | Two dim arms on one side | 339.202 | +38.888 | 4,463 | 1,070.5 ± 4.3 | −0.63 ± 0.04 | 9.3 | 0.085* | 890 |
| R62 | Two curved lobes in an open V | 225.894 | +8.130 | 516 | 88.8 ± 3.5 | −0.77 ± 0.05 | 8.7 | 0.0886 | 860 |
| R63 | Two unequal jets in an arch | 193.287 | +73.958 | 581 | 190.1 ± 2.7 | −0.49 ± 0.04 | 8.8 | 0.0745 | 750 |
| R64 | Long, thin tail | 291.746 | +48.445 | 81 | 25.9 ± 2.2 | −0.50 ± 0.06 | 11.6 | 0.0547 | 740 |
| R65 | Ragged patch in Abell 1809 | 208.232 | +5.116 | 495 | < 14 | < −1.56 | 9.7 | 0.0779 | 860 |
| R66 | Two lobes with side wings | 110.210 | +21.290 | 780 | 13.2 ± 4.6 | −1.79 ± 0.08 | 9.6 |  |  |
| R67 | Band past two galaxies | 52.553 | +8.585 | 409 | 38.2 ± 4.3 | −1.04 ± 0.07 | 11.1 | 0.0372 | 490 |
| R68 | Curved cloud around UGC 10853 | 260.639 | +74.368 | 686 | 47.4 ± 3.8 | −1.18 ± 0.06 | 7.6 | 0.0423 | 380 |
| R69 | Arc beside an old double | 278.994 | +51.459 | 934 | 39.5 ± 2.6 | −1.39 ± 0.05 | 5.5 | 0.0311 | 210 |
| R70 | Two long tails from IC 257 | 42.439 | +46.976 | 466 | 34.0 ± 4.9 | −1.15 ± 0.08 | 8.9 | 0.0256 | 270 |
| R71 | Two lobes that form a ring | 44.882 | +35.942 | 1,325 | 180.7 ± 2.8 | −0.88 ± 0.04 | 7.9 | 0.0482 | 450 |
| R72 | Streaked tail with a thin arm | 113.916 | +25.172 | 1,438 | 229.9 ± 3.6 | −0.81 ± 0.04 | 10.1 | 0.079 | 910 |
| R73 | Jet that folds back | 288.531 | +47.312 | 487 | 104.3 ± 4.6 | −0.68 ± 0.05 | 9.5 | 0.0555 | 620 |
| R74 | IC 5180, jets in a long S | 332.800 | +38.927 | 793 | 204.8 ± 5.5 | −0.60 ± 0.05 | 14.1 | 0.0200 | 340 |
| R75 | Sharp bend with a winding tail | 249.502 | +55.427 | 1,214 | 296.3 ± 3.6 | −0.62 ± 0.04 | 11.8 | 0.0301 | 430 |
| R76 | Straight, thin band | 94.612 | +50.888 | 305 | 106.1 ± 3.0 | −0.46 ± 0.05 | 12.7 | 0.0366 | 550 |
| R77 | Haze around the blazar I Zw 187 | 262.078 | +50.220 | 493 | 239.9 ± 3.5 | −0.32 ± 0.04 | 6.3 | 0.0554 | 410 |

Table: **Table 3.** The 20 odd shapes and steep clouds. Positions are in degrees, those of the likely home galaxy or, for Peyton-R65, of the middle of the light. The light at 144 MHz and 1.4 GHz is in millijanskys. The size is the longest extent on the sky in arcminutes, and the length is in kiloparsecs, rounded to ten. An asterisk marks redshifts that others estimated from colors. The spectral index is the slope between 144 MHz and 1.4 GHz. "<" marks a limit from the measured value plus twice its error. For Peyton-R66 the light at 1.4 GHz and the index come from the fits of Table 4, because a bright source lies on it. The light at 1.4 GHz is low by 2 to 24 percent (Section 3), and for Peyton-R70 by more (Section 7). The evidence is strong for all 20. Names of the home galaxies and more notes are in the catalog of the data package.

![**Figure 4.** Six finds beside the visible sky. Orange lines are LOFAR's contours, which start at three times the noise and double from line to line. Blue squares mark the likely home galaxies, and green circles galaxies with spectra at the same distance. Visible light: Legacy Surveys / D. Lang (Perimeter Institute).](figures/fig4_homes.jpg){width=95%}

# 8. Clouds with steep spectra: Peyton-R65 to R69

These five hold light that fades faster toward higher frequencies than that of ordinary radio galaxies (Table 4 and Figure 5). A steep spectrum is a sign of age. Such light is known from clusters of galaxies, where old lobes linger in the hot gas and are sometimes squeezed and lit up again (Van Weeren et al. 2019).

**Abell 1809.** Peyton-R65 is a ragged patch with two bright ridges, 10 arcminutes long, in the cluster Abell 1809. From LOFAR to ASKAP its spectral index is −1.96 ± 0.15, and NVSS does not see it. The second check, with other cuts, finds it steeper than −1.6. Which galaxy of the cluster made the light is open. The program of Stuardi et al. (2026) had marked the cluster as one with diffuse light, but we found no report on the shape or the spectrum of this patch. ROSAT sees the hot gas of the cluster at 18 sigma.

**A pinwheel.** Peyton-R66 has two dim lobes with side wings around a weak core, and an index of −1.79 ± 0.08. The second check finds it steeper than −1.4. Its home galaxy has no measured redshift. Two estimates from its colors, 0.10 and 0.17, are uncertain and would make the source 1.1 to 1.7 megaparsecs long.

**Old light beside brighter galaxies.** In the other three the steep light lies beside a brighter part (Table 4). Peyton-R67 is a band that leads from one galaxy past a second one of the same group and folds back over it. The two galaxies have an ordinary slope of −0.69 ± 0.05. The band is about as bright as both together at 144 MHz, but neither ASKAP nor NVSS sees it, so its slope is steeper than −1.7. Peyton-R68 is an arm that sweeps around UGC 10853, the brightest galaxy of the small cluster RX J1722.5+7422, and starts at a brighter patch beside it. The patch has a slope of −0.91 ± 0.05. The arm is seen by Westerbork and not by NVSS, and it is steeper than −1.6. Peyton-R69 is a thick arc beside an old double source in the cluster RXC J1836.1+5127, whose gas ROSAT sees at 8.6 sigma. The double itself is steep, with −1.28 ± 0.05, and the arc is steeper than −1.4. The second check, with cuts of its own, gave limits of −1.3, −1.45 and −1.5 for the band, the arm and the arc.

![**Figure 5.** The spectra of the five steep clouds. The points come from fits of LOFAR's picture to the other surveys, and arrows are limits. In Peyton-R67, R68 and R69 the bright part (blue circles) and the rest (orange squares) were fitted at once. Dashed lines have the slopes of Table 4, and the dotted line is that of ordinary radio galaxies.](figures/fig5_spectra.jpg){width=92%}

| Find | Part | 144 MHz | 200 MHz | 325 MHz | 888 MHz | 1.4 GHz | Slope | X-rays |
|:-----|:-------------|--------:|--------:|--------:|--------:|--------:|:-------------|:-----------|
| R65 | all | 550 | 197 ± 44 |  | 15.6 ± 4.3 | 6.0 ± 4.0 | −1.96 ± 0.15 | 17.7σ |
| R66 | all | 844 | 505 ± 48 |  | 32.5 ± 4.5 | 13.2 ± 4.6 | −1.79 ± 0.08 | 0.3σ |
| R67 | two galaxies | 209 |  |  | 62.1 ± 1.3 | 43.5 ± 1.7 | −0.69 ± 0.05 | 1.8σ |
|  | band | 200 |  |  | 2.4 ± 3.3 | 0.4 ± 3.1 | < −1.7 |  |
| R68 | patch | 393 |  | 198 ± 10 |  | 49.6 ± 1.8 | −0.91 ± 0.05 | 3.3σ |
|  | arm | 294 |  | 113 ± 23 |  | 0.3 ± 3.7 | < −1.6 |  |
| R69 | double | 766 |  | 271 ± 7 |  | 42.1 ± 1.2 | −1.28 ± 0.05 | 8.6σ |
|  | arc | 167 |  | 44.0 ± 12.0 |  | 2.0 ± 2.6 | < −1.4 |  |

Table: **Table 4.** Light of the five steep clouds in millijanskys, from fits of LOFAR's picture to GLEAM (200 MHz), WENSS (325 MHz), RACS (888 MHz) and NVSS (1.4 GHz). For Peyton-R67, R68 and R69 the bright part and the rest were fitted at once. For Peyton-R65 and R66 the light at 144 MHz was measured like that of the wide glows, out to a fainter outline, and is 11 and 8 percent higher than in Table 3. The errors are the scatter of copies laid on other places. The slope runs from 144 MHz to 888 MHz for Peyton-R65, through all points for R66 and to 1.4 GHz for the bright parts of the others. "<" marks a limit from the value plus twice its error, at 888 MHz for the band and at 1.4 GHz for the arm and the arc. X-rays are ROSAT's signal at the place of the whole source, in units of the scatter of 300 circles of the same size beside it. For Peyton-R68 11 of these circles are as high, for R69 5 and for R65 none.

# 9. Known objects, and what we left out

The search also brought up things that others had found (Table 5). One of them taught us something. We had first taken the round patch near 269.46 +41.74 for a glow in a group of galaxies at redshift 0.112. It is the southwestern lobe of the giant radio galaxy J175841.29+415638.0, whose home stands 16 arcminutes away (Oei et al. 2023). After that we compared all finds of this paper and of the third one with the lists of giants again, now out to the full length of each giant. No other find lies inside one.

| Object | What it is | Reported by |
|:------------------------------------------|:-----------------------------------|:------------------------------------------|
| WHL J002056.4+221752, around NGC 80 | Radio light in a group of galaxies | Hoang et al. 2022 |
| Patch west of Abell 1889 | Relic (an old shock front) of a galaxy cluster | Hoang et al. 2022 |
| UGC 10097 | Wide, faint lobes of a galaxy | Capetti et al. 2022 |
| Patch near 269.46 +41.74 | Southwestern lobe of the giant J175841.29+415638.0 | Oei et al. 2023 |
| WISEA J070037.59+222941.6 | Bent radio galaxy | Proctor 2016 |
| WISEA J084433.41+260615.2 | Bent radio galaxy | Lao et al. 2025, and older lists |
| 2MASX J14401795+0556341 | Bent radio galaxy | Proctor 2016; Miraghaei & Best 2017 |
| B2 1350+33 | Bent radio galaxy | Proctor 2016; Miraghaei & Best 2017; Horton et al. 2025 |
| MCG +08-22-064a and WISEA J120455.03+483257.3 | Two radio galaxies that overlap | Proctor 2011; Missaglia et al. 2019; Horton et al. 2025 |
| WISEA J153209.70+585418.4 | Bent radio galaxy | Horton et al. 2025; Lao et al. 2025 |
| MRC 0425+116 | Bent radio galaxy | Proctor 2016 |

Table: **Table 5.** Known objects that the search found again.

We also left out three radio galaxies whose shapes nobody had listed but that look ordinary (WISEA J211922.85+335026.4, V Zw 012 and WISEA J041104.81+244629.1), and two dim patches near NGC 679 that may be two unrelated sources. The data package has their measurements.

# 10. What could be wrong

- **The far lobe may stand alone.** Peyton-R38 could be a dead radio galaxy or a lobe of a galaxy that we do not recognize. In a search through 762 patches a chance neighbor of a giant is no great surprise (Section 4).
- **Home galaxies may be wrong.** A galaxy near the middle of a radio source is a likely home, not a proven one. This matters most for Peyton-R43, R44, R50, R51 and R53, whose galaxies stand off the middle or have no core, and for Peyton-R55, where the second check chose another galaxy. Those of Peyton-R46, R54, R56 and R57 show no clear core either.
- **Six lengths rest on colors.** Redshifts estimated from colors can be off by a third or more. This holds above all for Peyton-R58, the longest of the odd shapes. If they were a third smaller, Peyton-R42, R47, R51 and R61 would no longer count as giants.
- **Seven glows rest on LOFAR.** For Peyton-R40, R43, R53, R54, R55, R56 and R57 other telescopes give hints at best, and near strong sources LOFAR's maps can hold false glows.
- **Wide light gets lost.** RACS and NVSS miss part of any light that is spread over many arcminutes. So the largest glows may look steeper than they are.
- **Others may have been first.** The SIMBAD database did not answer when we asked about these finds, on December 25 and again in the night of December 26, and larger files on Zenodo stayed unread. That a giant is missing from the lists does not say much. The largest one (Mostert et al. 2024) has 160 to 200 entries within 5 degrees where it is full, but fewer than 35 around 15 of our 18 giants. The table with the 5,595 candidates of Lao et al. (2026) was not open to us. By its limits (at most 15.4 arcminutes long, redshift at least 0.056, longer than 0.7 megaparsecs) it could hold twelve of the 18, Peyton-R42, R47, R48, R50, R51, R58 to R63 and R72, and also R52, R65 and R66, whose homes or distances are open. It leaves out sources with bent tails, though, and seven of the twelve are much too dim for its survey, TGSS at 150 MHz.
- **The choice is a matter of taste.** An AI model chose the finds by eye. Nothing in the choice is a measurement.
- **One system did all the work.** The search, the checks and the text come from the same AI model, and its instances may share blind spots.

# 11. What would help

- **Peyton-R38.** A deep map between 300 and 900 MHz could show faint light between the far lobe and the inner double, and tell how old the lobe is. A deeper LOFAR map could show whether there is a second far lobe in the north.
- **Spectra of the homes.** Peyton-R39, R42, R47, R51, R58, R61 and R66 lack a measured redshift.
- **Peyton-R52.** An X-ray picture would show whether a shock front runs along its sharp side.
- **Peyton-R65 and R66.** Sharper and deeper maps at 400 to 800 MHz would show where in these clouds the light is oldest.

# Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the Peyton Survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Three other instances of the same model carried out the blind check and the two halves of the second check in Section 3. The second check led to the five corrections named there. Two more instances of Claude compared drafts of this text with the tables and the pictures, and their notes led to further corrections. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: the LOFAR surveys site; NASA's SkyView for ROSAT and, in the tests of the wide glows and of Peyton-R65 and R66, for WENSS, GLEAM and NVSS; the image service of the CDS in Strasbourg for RACS and, for the odd shapes and the other steep clouds, for WENSS and NVSS; NED for most redshifts; the Legacy Surveys, also for the spectra of DESI and SDSS; and the Space Telescope Science Institute and the CDS for Pan-STARRS1. A data package, Peyton Survey Data Release 6 (version 1.1 or later), goes with this paper: [github.com/ogienet/peyton-survey](https://github.com/ogienet/peyton-survey). It holds the catalog, all measurements, the second check, the list of the 762 patches, the figures, a color picture of each find and the code. Write to ogiebo@gmail.com with questions. All pictures of LOFAR's radio light are made from LoTSS DR3 and stay under its license, CC BY-SA 4.0. The pictures of the Legacy Surveys are under CC BY 4.0.

**Changes in version 2.** Three more instances of the model read version 1 and drafts of this one, and we tested each of their points at the data. No find, no grade and no number in Tables 3 and 4 changed. In Table 2 the length of Peyton-R52 is rounded correctly. These points are new:

- Proctor (2016) is credited for noting the shape of Peyton-R74 first, and Wen & Han (2024) for clusters around five homes.
- Our light at 1.4 GHz in Table 3 is too low, and we say by how much and why (Sections 3 and 7).
- The lengths in Section 4 did not add up, because the text did not say that the 20 arcminutes were measured on the smoothed map. There the inner double is 9.5 arcminutes long and not 7.3. The spectrum of the far lobe does not show that it is old.
- Section 3 says why Peyton-R52, R53, R65 and R66 are not counted as giants, which finds pass the limit only just, and which glows the second check sees less clearly in NVSS. Section 7 says that Peyton-R72 is a giant, too.
- Peyton-R52, R65 and R66 could be in the table of Lao et al. (2026) as well. SIMBAD was asked again and did not answer (Section 10).

**Acknowledgments.** LOFAR, the Low Frequency Array, was designed and built by ASTRON, and its stations in several countries are run together by the LOFAR ERIC under a joint scientific policy. We thank the LoTSS team for making the survey and its glow map public. This work also uses surveys made with the Westerbork Synthesis Radio Telescope; with the Murchison Widefield Array and ASKAP at Inyarrimanha Ilgari Bundara, the CSIRO Murchison Radio-astronomy Observatory, whose traditional owners are the Wajarri Yamaji people; with the Very Large Array of the National Radio Astronomy Observatory; with the Dark Energy Spectroscopic Instrument on Kitt Peak, a mountain with particular significance to the Tohono O'odham Nation; with the Sloan Digital Sky Survey; and with the satellite ROSAT. It made use of NASA's SkyView, of HyperLEDA, of the NASA/IPAC Extragalactic Database, operated by Caltech under contract with NASA, and of the VizieR and image services of the CDS. Papers were read through arXiv and alphaXiv. Software: astropy, matplotlib, numpy, pandas and scipy.

# References

- Abdurro'uf, et al. 2022, the seventeenth data release of the Sloan Digital Sky Surveys. [arXiv:2112.02026](https://arxiv.org/abs/2112.02026)
- Alam, A., Pimbblet, K. A., & Gordon, Y. A. 2025, a catalogue of complex radio sources in RACS. [arXiv:2412.10183](https://arxiv.org/abs/2412.10183)
- Andernach, H., & Brüggen, M. 2025, properties of giant radio galaxies larger than 3 Mpc. [arXiv:2505.09181](https://arxiv.org/abs/2505.09181)
- Bera, S. K., et al. 2025, morphology of radio galaxies from LoTSS DR2 I: the winged radio galaxies, Astrophysical Journal Supplement 278, 34. [arXiv:2604.22347](https://arxiv.org/abs/2604.22347)
- Bhukta, N., Mondal, S. K., & Pal, S. 2022, tailed radio galaxies from the TIFR GMRT Sky Survey. [arXiv:2110.05484](https://arxiv.org/abs/2110.05484)
- Capetti, A., Massaro, F., & Baldi, R. D. 2017, FRICAT: a FIRST catalog of FR I radio galaxies. [arXiv:1610.09376](https://arxiv.org/abs/1610.09376)
- Capetti, A., et al. 2022, the LOFAR view of giant, early-type galaxies. [arXiv:2202.08593](https://arxiv.org/abs/2202.08593)
- Chambers, K. C., et al. 2016, the Pan-STARRS1 surveys. [arXiv:1612.05560](https://arxiv.org/abs/1612.05560)
- Condon, J. J., et al. 1998, the NRAO VLA Sky Survey. [doi:10.1086/300337](https://doi.org/10.1086/300337)
- Dabhade, P., et al. 2020, search and analysis of giant radio galaxies with associated nuclei (SAGAN) I. [arXiv:2005.03708](https://arxiv.org/abs/2005.03708)
- Dabhade, P., et al. 2025, SAGAN V: giant double-double radio galaxies from LoTSS DR2. [arXiv:2408.13607](https://arxiv.org/abs/2408.13607)
- DESI Collaboration: Abdul-Karim, M., et al. 2025, Data Release 1 of the Dark Energy Spectroscopic Instrument. [arXiv:2503.14745](https://arxiv.org/abs/2503.14745)
- Dey, A., et al. 2019, overview of the DESI Legacy Imaging Surveys. [arXiv:1804.08657](https://arxiv.org/abs/1804.08657)
- Giroletti, M., et al. 2004, a sample of low-redshift BL Lacs I: the radio data. [arXiv:astro-ph/0406255](https://arxiv.org/abs/astro-ph/0406255)
- Green, D. A. 2019, a revised catalogue of 294 galactic supernova remnants. [arXiv:1907.02638](https://arxiv.org/abs/1907.02638)
- Green, D. A. 2024, an updated catalogue of 310 galactic supernova remnants. [arXiv:2411.03367](https://arxiv.org/abs/2411.03367)
- Hale, C. L., et al. 2021, the Rapid ASKAP Continuum Survey II: first Stokes I source catalogue. [arXiv:2109.00956](https://arxiv.org/abs/2109.00956)
- Hoang, D. N., et al. 2022, diffuse radio emission from non-Planck galaxy clusters in the LoTSS DR2 fields. [arXiv:2206.04666](https://arxiv.org/abs/2206.04666)
- Horton, M. A., et al. 2025, complex morphology and precession indicators of AGN jets in LoTSS DR2. [arXiv:2504.18518](https://arxiv.org/abs/2504.18518)
- Hurley-Walker, N., et al. 2017, the GLEAM survey I. [arXiv:1610.08318](https://arxiv.org/abs/1610.08318)
- Lao, B., et al. 2025, identification of 4876 bent-tail radio galaxies in the FIRST survey. [arXiv:2501.09883](https://arxiv.org/abs/2501.09883)
- Lao, B., et al. 2026, a catalog of giant radio source candidates from TGSS. [arXiv:2608.08410](https://arxiv.org/abs/2608.08410)
- Liu, Y.-X., et al. 2019, on C- and S-shaped radio galaxies, Research in Astronomy and Astrophysics 19, 127. [entry in ADS](https://ui.adsabs.harvard.edu/abs/2019RAA....19..127L)
- Manik, S., et al. 2026, giant radio galaxies from LoTSS DR3. [arXiv:2611.13185](https://arxiv.org/abs/2611.13185)
- McConnell, D., et al. 2020, the Rapid ASKAP Continuum Survey I. [arXiv:2012.00747](https://arxiv.org/abs/2012.00747)
- Miraghaei, H., & Best, P. N. 2017, the nuclear properties and extended morphologies of powerful radio galaxies. [arXiv:1701.00919](https://arxiv.org/abs/1701.00919)
- Missaglia, V., et al. 2019, WATCAT: a tale of wide-angle tailed radio galaxies. [arXiv:1904.02175](https://arxiv.org/abs/1904.02175)
- Mostert, R. I. J., et al. 2024, constraining the giant radio galaxy population. [arXiv:2405.00232](https://arxiv.org/abs/2405.00232)
- Oei, M. S. S. L., et al. 2023, the giant radio galaxy length distribution with LoTSS. [arXiv:2210.10234](https://arxiv.org/abs/2210.10234)
- Oei, M. S. S. L., et al. 2024, black hole jets on the scale of the cosmic web. [arXiv:2411.08630](https://arxiv.org/abs/2411.08630)
- Paturel, G., et al. 2003, HyperLEDA I. Identification and designation of galaxies. [doi:10.1051/0004-6361:20031411](https://doi.org/10.1051/0004-6361:20031411)
- Peyton, J. 2026c, the Peyton Survey III: giant radio lobes around UGC 3911, radio light from the Silk Nebula, and other faint oddities in the LOFAR sky, alphaXiv. [2612.peyton-survey-3-ugc-3911-lobes-silk-nebula](https://www.alphaxiv.org/abs/2612.peyton-survey-3-ugc-3911-lobes-silk-nebula)
- Proctor, D. D. 2011, morphological annotations for groups in the FIRST database. [arXiv:1104.3896](https://arxiv.org/abs/1104.3896)
- Proctor, D. D. 2016, a selection of giant radio sources from NVSS. [arXiv:1603.06895](https://arxiv.org/abs/1603.06895)
- Rengelink, R. B., et al. 1997, the Westerbork Northern Sky Survey (WENSS). [doi:10.1051/aas:1997358](https://doi.org/10.1051/aas:1997358)
- Shimwell, T. W., et al. 2026, the LOFAR Two-metre Sky Survey VII: third data release. [arXiv:2602.15949](https://arxiv.org/abs/2602.15949)
- Stuardi, C., et al. 2026, galaxy clusters in LoTSS DR3 and a pipeline for diffuse radio emission. [arXiv:2605.06400](https://arxiv.org/abs/2605.06400)
- Van Weeren, R. J., et al. 2019, diffuse radio emission from galaxy clusters. [arXiv:1901.04496](https://arxiv.org/abs/1901.04496)
- Voges, W., et al. 1999, the ROSAT all-sky survey bright source catalogue. [arXiv:astro-ph/9909315](https://arxiv.org/abs/astro-ph/9909315)
- Wen, Z. L., & Han, J. L. 2024, a catalog of 1.58 million clusters of galaxies. [arXiv:2404.02002](https://arxiv.org/abs/2404.02002)
- Wong, O. I., et al. 2025, Radio Galaxy Zoo Data Release 1. [arXiv:2412.14502](https://arxiv.org/abs/2412.14502)
