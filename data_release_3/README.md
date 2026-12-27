# Peyton Survey, Data Release 3

Version 1.6, December 27, 2026. Jason Peyton, ORCID 0009-0000-3123-2144, ogiebo@gmail.com.

The Peyton Survey looks for anomalies, oddities and curiosities in public space data. Its third round searched a map of the northern sky in radio light, the third data release of the LOFAR Two-metre Sky Survey (LoTSS). This release holds 37 finds, Peyton-R1 to Peyton-R37: seven in our galaxy and 30 beyond it, nine of them only probably, because we know no home galaxy for them. **Every find is a candidate. No professional astronomer has reviewed any of it yet.** An AI model, Claude Opus 5.6 by Anthropic, ran the search, wrote the programs and drafted the paper. Jason Peyton, an amateur astronomer, started the survey and set its goals.

**Others found some of these objects first, in other light.** The columns `first_report` and `first_report_link` in `tables/peyton_catalog_3.csv` say who, when and where. Please cite them, not us, for the discovery of those objects.

Data Release 2, of the survey's second round, holds ring-shaped galaxies in Euclid's first data release. All releases are at https://github.com/ogienet/peyton-survey.

## How to cite

- Paper: Peyton, J. 2026, The Peyton Survey III: giant radio lobes around UGC 3911, radio light from the Silk Nebula, and other faint oddities in the LOFAR sky, alphaXiv, https://www.alphaxiv.org/abs/2612.peyton-survey-3-ugc-3911-lobes-silk-nebula (version 7 goes with this release)
- Data: Peyton, J. 2026, Peyton Survey, Data Release 3, version 1.6.

The finds are on SkyDex, too: https://skydex.org/peyton-survey-3-radio-sky

## What changed in version 1.6

- **The light of the 22 odd shapes, Peyton-R8 to R29, is measured anew at both frequencies,** and with it their spectral index. We had added up NVSS inside outlines that were drawn on LOFAR's map with its beam of 20 arcseconds. NVSS has a beam of 45 arcseconds, and part of the light lies outside these outlines there. We had also counted LOFAR's light from the middle value of the whole cutout, shape included, and had left out the dim edges of the shapes. Now LOFAR's map is smeared to the beam of NVSS, both are added up in the same, wider area, and the zero level and the errors come from the surroundings and from copies of the area at other places.
- For the 16 shapes that NVSS shows, the old values at 1,400 MHz were too low by 2 to 37 percent. LOFAR's light at 144 MHz was too low for 17 of the 22, by 13 to 27 percent for Peyton-R19, R21 and R22 and by about 10 percent at most for the others. Of the 16 spectral indices, 14 are flatter than before, by up to 0.21, that of Peyton-R20 is the same, and that of R19 is steeper by 0.07. The errors at 1,400 MHz are larger for 21 of the 22.
- Six shapes have only a limit for the index: Peyton-R14, R18, R22 and R28 as before, and now also R10 and R12. NVSS shows these two at 2.0 and 2.1 sigma, not at 4.6 and 2.7 as we had written. We no longer call the spectrum of Peyton-R12 steep.
- The columns `flux_...` and `spectral_index...` of `odd_shapes.csv` have the new values. The catalog follows in `radio_144_MHz`, `radio_1400_MHz`, `spectral_index` and `seen_by`, and in the notes on Peyton-R10, R12 and R18. New: `odd_shapes_nvss.csv`, `odd_shapes_nvss_copies.csv` and `odd_shapes_nvss_catalog.csv`, with the programs `oddnvss.py` and `oddcat.py`.
- No find, no grade, no size and no length changed.

## What changed in version 1.5

- **The Canadian survey at 408 MHz** (Tung et al. 2017) has been looked at, which the paper had left open. It gives Peyton-R3 (1.7 sigma) and Peyton-R7 (2.1 sigma) one more weak hint each, with too little light for warm gas. No grade changes. At the rim of Peyton-R4 the survey ends, so it cannot say anything there.
- `galactic_plane_surveys.csv` has two more rows. Five tables are new: `cgps_408_ways.csv`, `cgps_408_together.csv`, `cgps_408_copies.csv`, `cgps_408_blind_check.csv` and `cgps_408_blind_paths.csv`. The programs `cgps408*.py` made the measurements.
- **SIMBAD** has answered in the meantime, through its copy at Harvard on December 26, but only about what lies within 5 arcseconds of our 37 positions. It names no earlier finder whom we had not credited. That says hardly anything about the wide shapes.

## What changed in version 1.4

Only texts changed, no find and no measurement.

- **Two of the finds in our galaxy have a measured speed along the line of sight.** This file and the paper had said that none has. Filaments of G159.6+7.3 (Peyton-R4) come toward us at about 170 kilometers per second (Fesen & Milisavljevic 2010). The glowing oxygen of the Silk Nebula (Peyton-R1) moves away from us at about 13, like the quiet gas around it (Wu et al. 2026, corrected by Wang 2026).
- **Five of the wide glows rest on LOFAR, not four.** Peyton-R35 is one of them.
- **SIMBAD:** we had written that this database has been down since December 20. We cannot support that date. It did not answer when we asked on December 25.
- **Supernova remnants:** the programs had read Green's list of 2019. We have now compared the finds with the 21 remnants that his list of 2024 added, and no find lies near one of them.
- The paper says that the largest lists of giant radio galaxies hardly cover our wide glows. It names the finds that the closed table of Lao et al. (2026) could hold.

## What changed in version 1.3

Only texts changed, no measurement.

- **Zenodo has been read,** as far as its smaller files go. No deposit there describes one of the odd shapes or wide glows. Peyton-R9, R15, R23 and R29 are there in a list of ordinary radio galaxies (Wong et al. 2025, Radio Galaxy Zoo Data Release 1).
- **For 19 of the 22 odd shapes we found no report of their shape.** The paper had said so of all 22, although it names Horton et al. (2025) and Lao et al. (2025) for Peyton-R9, R15 and R29.
- **The catalog names the LOFAR team's glow map** (Stuardi et al. 2026) at Peyton-R30 to R37, which come from it.
- Capetti et al. (2022) are credited for an earlier look at Peyton-R29 with LOFAR.

## What changed in version 1.2

The paper and the texts changed. In the tables no number changed, only the name of this group in `blind_check.csv` and `pictures/captions.csv`, and the text on Peyton-R5, which counts all five radio maps now.

- **Peyton-R30 to R37 are no longer called the eight widest glows.** They come from the LOFAR team's list of wide patches, but two of the odd shapes, Peyton-R29 (35 arcminutes) and Peyton-R19 (17), are wider than some of them.
- The abstract of the paper says that nine finds lie only probably beyond our galaxy, that the patch of Peyton-R30 is in the LOFAR team's glow map, and that Proctor (2016) has the inner part of Peyton-R33.
- The paper says which finds the list of Lao et al. (2026), which we could not read, could hold.
- New: `paper/source`, the text of the paper with the program that makes the PDF.

## What changed in version 1.1

The second check of the eight wide glows was finished after version 1.0. It led to these corrections.

- **Peyton-R35 is not one giant radio galaxy.** Its bright chain holds at least two radio galaxies with tails, inside one wide glow. The distance is unknown, so its home galaxy, redshift and length are gone.
- **The light of Peyton-R36 is about 600 millijanskys at 144 MHz, not 344.** Our program had cut out most of the bright southern end. That end is in older radio catalogs, and NVSS and WENSS show it.
- **UGC 3911 does not lie where the lobes of Peyton-R30 touch.** It lies inside the western lobe, 1.7 arcminutes from the center of the light.
- **Peyton-R31 is an oval** and has no separate lobes.
- **Earlier lists are credited** for Peyton-R9, R15 and R29 (Horton et al. 2025, Lao et al. 2025).
- New: `lobe_profile.csv`, `second_check_widest.json` and their programs. `blind_check.csv` and `wide_glows.csv` have more rows and columns. The columns `core_6arcsec_mJy_per_beam` and `noise_6arcsec_mJy_per_beam` are now called `core_sharp_map_mJy_per_beam` and `noise_sharp_map_mJy_per_beam`, because the sharper map has 9 arcseconds at declinations below about +16 degrees.

## What is in here

| Folder | Holds |
|---|---|
| `paper` | The paper as a PDF, and in `source` its text and the program that makes the PDF from it and the figures |
| `tables` | The lists and measurements described below |
| `maps` | The LoTSS map without its compact sources |
| `figures` | The eight figures of the paper |
| `pictures` | One color picture for each find. Radio light is orange. For the seven finds in our galaxy the glow of oxygen, sulfur or hydrogen stands beside it in blue, and for the others the visible sky lies behind it. `captions.csv` has a caption for each picture and says whose light it shows |
| `code` | The programs, and a notebook with every cell of the search and what it printed |

Positions are in degrees (J2000). Brightness is per beam: 20 arcseconds for LOFAR, and the beam of the survey named for the others.

**Sigma** is the height of a value above the middle of its copies, divided by their scatter. The copies are the same path moved and turned at random to nearby sky. The scatter is half the width that holds the middle 68% of them. The copies have more outliers than a bell curve, so a sigma cannot be turned into odds, and the number of copies that are as high is the safer guide.

## Tables

**`peyton_catalog_3.csv`**, 37 rows. The columns of the first catalog (`kind`, `object`, position, `what` was seen, `seen_by`, `listed_before`, `evidence`, `note`, `first_report`), and `size`, `redshift`, `size_kpc` (length in kiloparsecs), radio light at 144 and 1,400 MHz and `spectral_index`. `evidence` says how sure we are that the light and its shape are real, not what the thing is: `strong` when a second telescope confirms it or, for a shape, when it stands far above the noise, `fair` when it is probably real but the second telescope is weak or missing, `thin` when it may be a flaw of the map. For Peyton-R30 to R37 the position is that of the likely home galaxy (for R35 the middle of the glow). Their light at 144 MHz is the wide light alone unless the entry says more.

*The seven finds in our galaxy*

**`thread_measurements.csv`**, 46 rows. Brightness on each path in every survey that covers it. Light was counted within `half_width_deg` of the path, and the sky beside it from `sky_from_deg` to `sky_to_deg`. `excess_microJy_per_beam` is the mean on the path less that sky. `middle_of_copies`, `scatter_of_copies`, `sigma`, `copies` and `copies_as_high` are the test against the copies. For LOFAR there are four more columns: the highest copy, the sigma with the ordinary standard deviation as the unit, and the count in a second set of 1,500 copies. `path_covered` is the share of the path with data.

**`thread_parts.csv`**, 61 rows. The same for each part of a path.

**`thread_copies_lofar.csv`**, 16,500 rows. The value of each copy in the LOFAR tests. `set` 1 holds the 300 copies that every sigma is based on, `set` 2 the 1,500 more that were drawn for the eight main paths.

**`thread_profiles.csv`**, 313 rows. Brightness in strips beside the paths, by distance, east positive.

**`thread_paths.csv`**, 1,102 rows. The paths, point by point.

**`gleam_test.csv`**, 15 rows. Peyton-R1, R5 and R6 in the four bands of GLEAM, the survey of the Murchison Widefield Array, after the sources of the LoTSS list were taken out. The last row of each find puts the bands together, as a share of the light that LOFAR's value predicts.

**`galactic_plane_surveys.csv`**, 10 rows. Peyton-R3 and R7 in five maps of the plane of the Milky Way at 0.4 to 4.8 GHz, in millikelvins, beside what an ordinary spectrum and warm gas would give.

**`cgps_408_ways.csv`**, 6 rows. The Canadian survey at 408 MHz with three ways to treat the compact sources in the map. The first way is the one that counts.

**`cgps_408_together.csv`**, 4 rows. The two Canadian maps taken together, and with Westerbork's, on the same 600 copies, as a share of the light that LOFAR predicts for a brightness that falls with frequency to the power of -2.7.

**`cgps_408_blind_check.csv`**, 16 rows. A second measurement at 408 MHz by another instance of the AI with programs of its own, on eight paths, in two ways each. It did not know which two paths were real.

**`cgps_408_blind_paths.csv`**, 416 rows. These eight paths, point by point, with half the width of the path and the two edges of the strips beside it. P5 is Peyton-R3 and P6 is Peyton-R7. The other six are moved copies.

**`cgps_408_copies.csv`**, 600 rows. The 300 moved copies of each path at 408 MHz, in millikelvins.

**`arc_radius.csv`**, 8 rows. The distance from the center of the circle at which Peyton-R2 is brightest, in eight pieces, in radio and in sulfur light.

**`offset_control.csv`**, 5 rows. How far the radio light lies from the visible light on the five paths drawn on visible light, in degrees. For Peyton-R2 it is measured from the center of the circle, so a negative value is farther in.

**`xray_test.csv`**, 3 rows. ROSAT's soft X-ray background inside the circle of Peyton-R2 divided by that around it, in three bands, and the same at other places as far from the plane of the Milky Way.

**`hydrogen_receding.csv`**, 4 rows. Hydrogen within 3 degrees of the center of that circle in four ranges of velocity, in 10^18 atoms per square centimeter, beside twelve discs of the same size outside it (HI4PI).

**`hydrogen_on_the_arc.csv`**, 257 rows. The 21 cm line of hydrogen on the path of Peyton-R2 less the sky beside it, velocity by velocity, in kelvins, and its height above the copies in sigma.

**`ultraviolet_test.csv`**, 8 rows. The same test on the far-ultraviolet map of GALEX.

**`warm_gas_test.csv`**, 8 rows. The radio light in kelvins (K) beside the most that warm gas could give, worked out from its hydrogen light in rayleighs (R), without dust and with all the dust in front.

*The 22 odd shapes*

**`odd_shapes.csv`**, 22 rows. Size and area of the outline on LOFAR's map, radio light at 144 and 1,400 MHz and spectral index from `odd_shapes_nvss.csv` (in a wider area than `area_arcmin2`), the likely home galaxy with its redshift, length in kiloparsecs, and the score of the second check. Where NVSS shows less than 2.5 times its error, `flux_1400_is_limit` is true, and `flux_1400_limit_mJy` and the index come from the measured value plus twice the error. `nearest_radio_peak_to_home_arcsec` is the distance from the home galaxy to the nearest peak in the sharper map.

**`odd_shapes_nvss.csv`**, 22 rows. How the light of the odd shapes was measured (`oddnvss.py`). LOFAR's map was smeared to the 45 arcseconds of NVSS, and both were added up in the outline widened by about 30 arcseconds (`area_arcmin2`). `neighbors_taken_off_mJy` is the light of other sources that was taken off NVSS, from LOFAR's map with a spectral index of -0.7. The errors, and what the zero levels of the surroundings leave over (`..._zero_level_taken_off_mJy`), come from copies: 200 of 1,500 places, those where the neighbors send in the most similar amount of light (`neighbors_at_the_copies_mJy`). At Peyton-R29 this is more than at the shape itself, whose neighbors were cut out one by one. The error of the index allows for 10 percent in LOFAR's light, the limits do not. The last column has LOFAR's light as it stood in the tables up to version 1.5.

**`odd_shapes_nvss_copies.csv`**, 4,400 rows. The 200 copies of each shape: what NVSS gives there, how much of it should come from the neighbors, and the light of LOFAR's map without them.

**`odd_shapes_nvss_catalog.csv`**, 22 rows. A check from outside: how many entries of NVSS's own catalog (Condon et al. 1998, VizieR VIII/65) lie in each area, and their sum. The catalog holds only what stands out from the noise, so the sum is a lower limit. It is below our value for every shape.

*The eight wide glows*

**`wide_glows.csv`**, 11 rows. Peyton-R30 to R37, and three glows that others had reported before us. The light at 144 MHz inside the outline without compact sources and bright jets, the outline's area, longest extent and direction (north through east), the likely home galaxy with its redshift, the length in kiloparsecs, the power, the highest value within 6 arcseconds of the galaxy in the sharper map, and the light in GLEAM, WENSS and NVSS from a fit of LOFAR's picture, with its error, its height in sigma and the number of 200 moved copies that are as high. `bright_source_size_arcmin` is the length of the bright inner part, where there is one. The columns that begin with `second_check` hold what another instance of the AI measured with a program of its own: the wide light alone (for R32 only the hooks, for R33 only the outer lobes), all light of the source in two ways, and the size. `correction` says what changed in version 1.1.

**`second_check_widest.json`**. The full results of that second measurement, with its method.

**`lobe_profile.csv`**, 13 rows. Light of Peyton-R30 along its long axis, in strips 4 arcminutes long, in LOFAR and GLEAM.

**`widest_patches.csv`**, 257 rows. All patches of the glow map of Stuardi et al. (2026) that are larger than 50 square arcminutes, the largest first, with known objects nearby. `find` names the eight finds and the three that others had reported.

*The tests*

**`high_copies.csv`**, 36 rows. The copies that are as high as the real path in the LOFAR tests, and the place on each of them where the light is brightest.

**`copies_without_spots.csv`**, 10 rows. The same tests after the places behind the high copies were left out.

**`home_peaks.csv`**, 13 rows. For each odd shape with a home galaxy, how close the nearest radio peak lies to it, and how often a random place in the same shape lies within 2.5 arcseconds of one.

**`blind_check.csv`**, 84 rows. Scores that a second instance of the AI gave pictures without knowing which ones were finds.

**`known_objects_found_again.csv`**, 18 rows. Known objects that the search came upon.

*The full lists*

**`long_radio_threads.csv`**, 2,479 rows. Long, thin features in the map, with the answer of the line filter (`strength_in_local_scatter`). The direction on the sky, from north through east, is 90 + 5 x `angle_index_of_36` degrees, less 180 where it comes to 180 or more. Fields overlap, so a thread can be listed twice. Rows with the same number in `place` lie at the same place.

**`threads_with_optical_partner.csv`**, 2,178 rows. Places where a radio thread runs along a thread of oxygen (`oiii`), hydrogen (`halpha`) or sulfur (`sii`) light. `weaker_of_the_two` is the weaker of the two answers, and rows with the same number in `place` lie at the same place.

**`threads_with_mirrored_optical_map.csv`**, 1,386 rows. The same with each optical map mirrored, which shows how many matches chance makes.

**`ring_candidates.csv`**, 25,058 rows. Answers of the ring detector, with its score from 0 to 1. `size_class` 1 is for rings of about 0.7 to 3 arcminutes, 2 for 1.4 to 6 and 4 for 3 to 11. `looked_at_by_eye` marks the ones that were looked at.

**`smooth_glows.csv.gz`**, 48,934 rows. Faint glows found by our own program. `peak` is the highest signal over noise, `area` is in square arcminutes, `rad` is the radius in arcseconds of a circle of that area, `axr` the axis ratio (1 is round), `fill` the share that the glow fills of the circle around it, `sat` the share at the bright end of the scale, `masked` the share behind compact sources, `sb` and `hsb` the median brightness in the 20 and 6 arcsecond maps in millijanskys per beam, `rim` and `rimd` how much brighter the edge is than the middle, in units of the noise (as seen, and smoothed), `noise` the local noise, `bignear` the number of bright pixels close by, `tile` the HEALPix tile (order 6, nested), and `ai` the share that the glow map of Stuardi et al. (2026) marks too.

**`ai_map_patches.csv.gz`**, 149,943 rows. The patches of that glow map, with their position, area and reach.

In the last two lists, seven pairs of columns name a known object that could explain a glow, with its distance in arcminutes (`_sep`): `cluster3822` (galaxy clusters of Stuardi et al. 2026), `wh24` (galaxy clusters of Wen & Han 2024), `galaxy` (nearby galaxies in HyperLEDA), `giant` (giant radio galaxies of Oei et al. 2023 and Mostert et al. 2024), `snr` (supernova remnants of Green 2019), `ring` (known odd radio circles) and `strong` (NVSS sources above 0.7 janskys). `l` and `b` are galactic coordinates.

## Map

`maps/lotss_dr3_without_compact_sources.fits.gz` is the 20 arcsecond map of LoTSS DR3 with bright and compact sources masked, averaged over pixels of 3.4 arcminutes. Our tests used the same map with pixels of 51.5 arcseconds, which `coarse.py` makes. It is a HEALPix map (order 10, NSIDE 1024, nested, equatorial). Values are microjanskys per beam, and -32768 marks places without data.

## Programs

They read the public archives and keep most of what they download in a folder `.cache`. `rlib.py` and `hips.py` read the maps, `coarse.py` masks the compact sources, `filfind.py`, `run_fil.py` and `run_sr.py` look for threads, `ringnet.py`, `train_ring.py`, `fit_ring.py` and `scan_ring.py` train and run the ring detector, `glowfind.py` finds glows, and `known.py` compares positions with the lists of known objects. `ridge.py`, `measure.py`, `othersky.py` and `othertest.py` draw and test the paths, `morecopies.py`, `gleam.py` and `planesurveys.py` make the further tests, the programs `cgps408get.py`, `cgps408.py`, `cgps408src.py`, `cgps408test.py`, `cgps408joint.py` and `cgps408final.py` fetch and measure the Canadian maps at 408 MHz, `cgps408check1.py` to `cgps408check4.py` are the four steps of the second measurement there, `arccircle.py`, `uvtest.py`, `xray.py`, `hicube.py`, `hiarc.py`, `pulsarchance.py`, `planejoint.py` and `copywhere.py` look closer at the finds in our galaxy, `oddlist.py`, `oddmeas.py`, `oddnvss.py` and `homepeaks.py` measure the odd shapes, `oddcat.py` looks them up in the catalog of NVSS, `widelist.py`, `widelobes.py`, `widetest.py` and `widetable.py` the wide glows, `lobe_profile.py` makes the profile of Peyton-R30, `second_check_maps.py` and `second_check_widest.py` are the programs of the second check, and `finds.py` holds the words of the catalog. `skymap.py`, `arcfig.py`, `oddfig.py`, `widefig.py` and the notebook draw the figures, and `shapepics.py`, `widepics.py` and `glowpics.py` the color pictures. The notebook holds the first 400 steps of the search. Later steps, with corrections and the widest glows, were made with the programs in this folder.

## Where the data come from, and terms

Everything here was made from public archives: LoTSS DR3 (lofar-surveys.org), the Northern Sky Narrowband Survey DR0.2 of Stefan Ziegenbalg, WENSS, GLEAM, TGSS, RACS and NVSS, the Canadian Galactic Plane Survey (its 408 MHz maps from the Canadian Astronomy Data Centre), the surveys of the Effelsberg and Urumqi telescopes, GALEX, ROSAT, WISE, 2MASS, HI4PI, the ATNF pulsar catalog, HyperLEDA, the Legacy Surveys, Pan-STARRS, NED and the dust maps at IRSA. If you use their measurements, please acknowledge them as each asks.

Our own part, the lists, measurements, text, figures and programs, is under the license CC BY 4.0 (see `LICENSE.txt`). Everything that shows LOFAR's radio light, which is the map, the pictures and the radio panels of the figures, is made from LoTSS DR3 and stays under its license, CC BY-SA 4.0. The blue panels in the pictures of Peyton-R1 to R7 and the visible light in Figures 2, 3 and 4 are from the Northern Sky Narrowband Survey and stay under its license, CC BY-NC-SA 4.0. `LICENSE.txt` has the details.

## Known limits

- LoTSS holds back light that is wider than about half a degree. Wide, smooth glows are fainter in this map than in the sky, or missing.
- Peyton-R3 and Peyton-R7 were found in the LOFAR map alone and tested on paths drawn on the same map, which flatters them. Peyton-R7 may be a flaw.
- For Peyton-R1, R4, R5 and R6 the line of the path comes from visible light, but the stretch was chosen after both maps had been seen.
- None of the seven finds in our galaxy has a measured distance. Speeds along the line of sight have been measured for two, G159.6+7.3 and the Silk Nebula.
- The home galaxies of the odd shapes and the wide glows are likely choices, not certain ones, and both were picked by eye.
- NVSS loses part of any light that is spread over many arcminutes, so the widest odd shapes, Peyton-R10, R19, R20 and R29, may be less steep than the tables say.
- The light of the wide glows depends on how one takes compact sources and jets away. For most of them the second check got values up to 16% lower or higher, for Peyton-R34 28% higher, and for Peyton-R35 two thirds higher. For Peyton-R31, R32, R33, R35 and R37 other telescopes give hints at best.
- On Zenodo we read only files up to 25 megabytes (359 of them, on December 25, 2026). SIMBAD has answered only about the exact positions of the finds, and the table of the giant radio source candidates of Lao et al. (2026) was not open to us. By the limits of that list, 13 of the other 30 finds could be in it: Peyton-R8, R10, R12, R13, R15, R16, R20, R21, R22, R25, R27, R28 and R34. So could bright parts of Peyton-R19, R32 and R35 on their own. But that list leaves out sources with bent tails, and most of the 13 are probably too faint for its survey, TGSS. More of the finds may be known.
- A few values of the second check stand only in the paper: the bright end of Peyton-R36 in WENSS and NVSS (5.2 and 6.4 sigma), and the hints of Peyton-R31 in NVSS and RACS (2.7 and 2.9 sigma).
