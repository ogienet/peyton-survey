"""Writes README.md and LICENSE.txt of the data release. The numbers of rows come from the tables themselves."""
import json,sys; sys.path[:0]=['peyton6']
import tables6 as T
N,ROMAN,ORD=T.N,T.ROMAN,T.ORD; DAY='December 27, 2026'; VERSION='1.1'; TITLE=open('peyton6/title6.txt',encoding='utf-8').read().strip(); LINK='https://www.alphaxiv.org/abs/2612.peyton-survey-6-dim-lobes-steep-radio-clouds'          # LINK: the address of the paper, once it is out
def readme(n):
    t=f"""# Peyton Survey, Data Release {N}

Version {VERSION}, {DAY}. Jason Peyton, ORCID 0009-0000-3123-2144, ogiebo@gmail.com.

The Peyton Survey looks for anomalies, oddities and curiosities in public space data. Its {ORD} round went through the middle-sized patches of faint, spread-out radio light in the third data release of the LOFAR Two-metre Sky Survey (LoTSS). This release holds 40 finds, Peyton-R38 to Peyton-R77: 20 wide glows, 15 radio galaxies with odd shapes and five clouds with steep spectra. **Every find is a candidate. No professional astronomer has reviewed any of it yet.** An AI model, Claude Opus 5.6 by Anthropic, ran the search, wrote the programs and drafted the paper. Jason Peyton, an amateur astronomer, started the survey and set its goals.

**Others found some of these objects first.** The columns `first_report` and `first_report_link` in `tables/peyton_catalog_{N}.csv` say who and where. Please cite them, not us, for the discovery of those objects.

Data Release 3 holds the first radio round, Peyton-R1 to R37. All releases are at https://github.com/ogienet/peyton-survey.

## How to cite

- Paper: Peyton, J. 2026, {TITLE}, alphaXiv{', '+LINK if LINK else ''} (version 2 goes with this release)
- Data: Peyton, J. 2026, Peyton Survey, Data Release {N}, version {VERSION}.

## What changed in version 1.1

No find, no grade and no measured value changed. Three readers, all of them instances of the AI, went through version 1.0 and the drafts of this one, and each of their points was tested at the data.

- **Peyton-R74 has another first report.** D. D. Proctor (2016) had it in a list of giant radio sources, with the remark that it may be W-, S- or Z-shaped. Version 1.0 named only Capetti et al. (2022), who saw its two dim lobes with LOFAR.
- **The light at 1.4 GHz in `odd_shapes.csv` is too low,** by 2 to 24 percent, and the index too steep by 0.01 to 0.12. We had added it up inside outlines drawn on LOFAR's map, and NVSS, which is less sharp, puts some of it outside. The numbers are not corrected yet. `nvss_outside_outline.csv` is new and gives the share for each find (`nvss_outside.py`). Peyton-R70 is a special case: NVSS dips below zero on its tails, and with the light of the jets alone its index would be -0.90 and not -1.15.
- **The length of Peyton-R38.** The 20 arcminutes are measured on the map that is smoothed to 60 arcseconds. There the inner double of B2 1736+37B is 9.5 arcminutes long, and on the sharp map 7.3. The paper had not said so, and its lengths did not add up. With the least smoothing the whole is 19.4 arcminutes or 3.1 megaparsecs long. New: `far_lobe_lengths.csv`, `far_lobe_galaxies.csv` and the program `farlobe6.py`.
- **Which finds count as giants.** The paper says why Peyton-R52, R53, R65 and R66 are not among the 18, that Peyton-R72 is one of them, and that Peyton-R47, R63 and R64 pass the limit only just.
- **Wen & Han (2024)** list clusters around the home galaxies of Peyton-R43, R58, R59, R63 and R68. The notes of the catalog name them now.
- **`seen_by` is more exact** for Peyton-R67 to R70: NVSS shows only their bright part, and Westerbork (WENSS) sees the arm of R68 and the arc of R69.
- The texts on Peyton-R38, R59, R65, R66 and R68 were firmer than the measurements, or could be misread. This file describes some tables more exactly, too.
- **SIMBAD** was asked again in the night of December 26, and it did not answer.

## What is in here

| Folder | Holds |
|---|---|
| `paper` | The paper as a PDF, and in `source` its text and the program that makes the PDF from it and the figures |
| `tables` | The lists and measurements described below |
| `figures` | The five figures of the paper |
| `pictures` | One color picture for each find. Radio light is orange, and the visible sky lies behind it. `captions.csv` has a caption for each picture and says whose light it shows |
| `code` | The programs |

Positions are in degrees (J2000). Light is in millijanskys (mJy). Lengths take a Hubble constant of 70 kilometers per second per megaparsec and a matter density of 0.3.

**Sigma** is the light of a source in another survey divided by the scatter of 200 copies. LOFAR's picture of the source is smeared to the beam of that survey and fitted to its map. The copies are the same picture moved and turned to other places in the field. `copies_as_high_of_200` counts the copies that reach the value of the source.

## Tables

**`peyton_catalog_{N}.csv`**, {n[f'peyton_catalog_{N}.csv']} rows. The columns of the first catalog (`kind`, `object`, position, `what` was seen, `seen_by`, `listed_before`, `evidence`, `note`, `first_report`), and `size`, `redshift`, `size_kpc` (length in kiloparsecs), radio light at 144 and 1,400 MHz and `spectral_index`. `evidence` says how sure we are that the light and its shape are real, not what the thing is: `strong` when a second telescope confirms it (at 3 sigma or more for the wide glows) or, for an odd shape, when it stands far above the noise, and `fair` when it is probably real but the second telescope is weak or missing. The position is that of the likely home galaxy. For Peyton-R52 and R65, which have no single likely one, it is the middle of the light. Lao et al. (2024), named at Peyton-R62, is their catalog of FR II radio galaxies (VizieR J/other/RAA/24.C5021).

**`wide_glows.csv`**, {n['wide_glows.csv']} rows. The likely home galaxy with its redshift, the middle of the light, the light at 144 MHz with the core and jets of the home galaxy and without them (`wide_light_alone`), the area and longest extent of the outline, the length, and the light in GLEAM, WENSS, RACS and NVSS with its error, its sigma and the number of copies that are as high. `neighbors_with_spectra` counts the rows of `neighbors.csv`. For Peyton-R38 the light, its middle and the area are those of the far lobe, and size and length include the inner double, both as they look on the map smoothed to 60 arcseconds.

**`odd_shapes.csv`**, {n['odd_shapes.csv']} rows. The same for the odd shapes and the steep clouds: light at 144 and 1,400 MHz over the same area, size, spectral index, home galaxy, redshift and length. Where `nvss_is_limit` is true, NVSS shows less than twice its error. The light at 1,400 MHz is that inside the outline drawn on LOFAR's map and is not corrected for the light outside it (see `nvss_outside_outline.csv`). Where `nvss_is_limit` is true, the index is a limit from the value plus twice its error. For Peyton-R66 the light at 1,400 MHz and the index come from `steep_clouds.csv`, and for Peyton-R70 that light is too low and the index too steep (see `note`).

**`nvss_outside_outline.csv`**, {n['nvss_outside_outline.csv']} rows. The share of each source's light that NVSS, with its beam of 45 arcseconds, leaves inside the outline of `odd_shapes.csv`, from LOFAR's picture smeared to that beam, and by how much the index would be flatter with all of it.

**`steep_clouds.csv`**, {n['steep_clouds.csv']} rows. The light of the steep clouds in up to four surveys, from fits of LOFAR's picture, and the slope of the spectrum. For Peyton-R67, R68 and R69, and for the jets and tails of Peyton-R70, the bright part and the rest were fitted at once and have a row each (`part`). A slope that starts with `<` is a limit, from the value plus twice its error. A value below zero counts as zero there.

**`racs_calibration.csv`**, {n['racs_calibration.csv']} rows. The maps of RACS are not equally sharp everywhere. This is the effective area of their beam at the finds that we fitted there, measured on single sources of the field with the light that the survey's own list gives (Hale et al. 2021) or, north of declination +30, with the light that follows from LoTSS and NVSS, and its error (`racsbeam.py`).

**`northern_patch.csv`**, {n['northern_patch.csv']} rows. The light of the patch 18 arcminutes north of B2 1736+37B, at 264.610 +37.858, which probably belongs to a nearer group of galaxies.

**`far_lobe_lengths.csv`**, {n['far_lobe_lengths.csv']} rows. How long Peyton-R38 is on LOFAR's 20 arcsecond map with more and with less smoothing, and its inner double on the 6 arcsecond map. The outlines lie at three times the scatter. The ends are given in arcminutes north of the core.

**`far_lobe_galaxies.csv`**, {n['far_lobe_galaxies.csv']} rows. The galaxies with DESI spectra that the paper speaks of at Peyton-R38: all within 5 arcminutes of the middle of the far lobe, and those at redshift 0.132 to 0.139 within 7 arcminutes of the brightest spot of the northern patch.

**`second_check.csv`**, {n['second_check.csv']} rows. Our values beside those of two more instances of the AI, one for the wide glows and one for the shapes, which got only the positions and used programs of their own. `second_home` is the galaxy that they took for the home, with their confidence, and `second_on_parts` what they found for the parts of the steep clouds.

**`blind_check.csv`**, {n['blind_check.csv']} rows. Scores that another instance gave pictures without knowing which ones were finds: 52 places on our list at that time and 28 empty places.

**`xray_test.csv`**, {n['xray_test.csv']} rows. Counts of the ROSAT All-Sky Survey (hard band) in a circle as wide as the source, but with a radius of 3 arcminutes at least and 6 at most, beside 300 circles of the same size in the same field. The X-rays at Peyton-R64 come from the cluster CIZA J1926.1+4833, which lies farther away, and those at Peyton-R77 from the blazar itself.

**`neighbors.csv`**, {n['neighbors.csv']} rows. The galaxies with spectra within 1 megaparsec of a home and within about 1,100 kilometers per second of its speed (for Peyton-R52, within 12 arcminutes of the middle of the light and near redshift 0.092; for Peyton-R65, of the galaxy WISEA J135254.06+050713.9 in the patch). The home itself can be among them.

**`patches_20_to_50.csv`**, {n['patches_20_to_50.csv']} rows. All patches of the glow map of Stuardi et al. (2026) with 20 to 50 square arcminutes, the largest first, with their position, area and reach. Seven pairs of columns name a known object nearby that could explain a patch, with its distance in arcminutes (`_sep`): `cluster3822` (galaxy clusters of Stuardi et al. 2026), `wh24` (galaxy clusters of Wen & Han 2024), `galaxy` (nearby galaxies in HyperLEDA), `giant` (giant radio galaxies of Oei et al. 2023 and Mostert et al. 2024), `snr` (supernova remnants of Green 2019), `ring` (known odd radio circles) and `strong` (NVSS sources above 0.7 janskys). `l` and `b` are galactic coordinates. `find` names our find in the patch. About 200 patches, which these lists explain, were set aside without a closer look. The table does not say which ones.

**`pairs_beside_giants.csv`**, {n['pairs_beside_giants.csv']} rows. The listed giant radio galaxies that have two unexplained patches of 2.5 square arcminutes or more beyond their ends and on opposite sides. The size and the redshift are those of the lists of Mostert et al. (2024) and Oei et al. (2023). Chance gives more such pairs than there are, so this is no list of finds.

**`known_objects_found_again.csv`**, {n['known_objects_found_again.csv']} rows. Known objects that the search came upon.

**`left_out.csv`**, {n['left_out.csv']} rows. Places that we measured and then left out, with the reason and both measurements. Three more, which others had reported (NGC 80, Abell 1889 and UGC 10097), are in `known_objects_found_again.csv`.

## Programs

They read the public archives and keep what they download in a folder `.cache`. `rlib.py`, `hips.py`, `racs.py` and `sv.py` read the maps, `racsbeam.py` measures how sharp those of RACS are, `known.py` and `ned.py` compare positions with lists of known objects. `wide2.py`, `remeas.py` and `wide2test.py` measure the wide glows and test them in the other surveys, `oddmeas.py` measures the odd shapes, `nvss_outside.py` works out how much of their light NVSS puts outside the outlines, `arms6.py` splits the steep clouds into bright parts and dim light, `rosat6.py` counts the X-rays, `pairs6.py` looks for pairs of patches beside listed giants, `farlobe6.py` measures the length of Peyton-R38 and lists the galaxies around it, and `paperscan.py` searches the text of papers on arXiv for the places and names of the finds. `second_check_wide.py` and `second_check_shape.py` are the programs of the second check. `list6.py` holds the finds with their texts, `final6.py` puts all values together, `tables6.py`, `figs7.py` and `pics7.py` make the tables, figures and pictures, and `pack6.py` and `readme6.py` make this package. The other programs belong to the search and draw maps for the eye.

## Where the data come from, and terms

Everything here was made from public archives: LoTSS DR3 (lofar-surveys.org) and its glow map, WENSS, GLEAM, RACS and NVSS, DESI DR1 and SDSS DR17 (through the viewer of the Legacy Surveys), the Legacy Surveys, Pan-STARRS1, ROSAT and NED. If you use their measurements, please acknowledge them as each asks.

Our own part, the lists, measurements, text, figures and programs, is under the license CC BY 4.0 (see `LICENSE.txt`). Everything that shows LOFAR's radio light, which is the pictures and the radio panels of the figures, is made from LoTSS DR3 and stays under its license, CC BY-SA 4.0. `LICENSE.txt` has the details.

## Known limits

- The finds were chosen by eye, and the home galaxies are likely choices, not certain ones.
- Peyton-R39, R42, R47, R51, R58 and R61 have only a redshift that others estimated from colors, so their lengths are uncertain. Peyton-R66 has no reliable redshift.
- For Peyton-R40, R43, R53, R54, R55, R56 and R57 other telescopes give hints at best.
- RACS and NVSS miss part of any light that is spread over many arcminutes, so the largest glows may look steeper than they are.
- The SIMBAD database did not answer when we asked on December 25 and again in the night of December 26, on Zenodo we read only files up to 25 megabytes, and the table of the giant radio source candidates of Lao et al. (2026) was not open to us. More of the finds may be known.
- The largest list of giant radio galaxies (Mostert et al. 2024) hardly covers the sky around 15 of the 18 finds that would be giant radio galaxies (a single galaxy as the likely home, longer than 0.7 megaparsecs). Not counted there are Peyton-R66, which has no reliable redshift, and Peyton-R52, R53 and R65, for which we cannot name a single galaxy.
"""
    return t
LICENSE=f"""Peyton Survey, Data Release {N}
Copyright (c) 2026 Jason Peyton

The lists, measurements, text and programs in this package are licensed under the
Creative Commons Attribution 4.0 International License (CC BY 4.0).

You may share and adapt them for any purpose, also commercially, as long as you give
credit, link to the license and say what you changed.

License summary: https://creativecommons.org/licenses/by/4.0/
Full text:       https://creativecommons.org/licenses/by/4.0/legalcode

What is made from other people's pictures stays under their licenses:

1. LOFAR's radio light. The pictures in "pictures" and the radio panels of Figures 1 to 3
   are made from the third data release of the LOFAR Two-metre Sky Survey (Shimwell et al.
   2026, doi:10.25606/SURF.LoTSS-DR3), which is under CC BY-SA 4.0,
   https://creativecommons.org/licenses/by-sa/4.0/ and so are they, and so are the contours
   in Figures 1 and 4. We took out compact sources or left them in, smoothed the maps and
   added the colors.

2. The visible sky in the pictures and in Figures 1 and 4:
   Legacy Surveys / D. Lang (Perimeter Institute), CC BY 4.0, and the Pan-STARRS1 Surveys,
   color by CDS. The file "captions.csv" says which of the two each picture shows.

The names of the surveys and archives do not mean that they endorse this work.
"""
if __name__=='__main__':
    n=json.load(open('.cache/r6/rows6.json')); open('peyton6/README.md','w',encoding='utf-8').write(readme(n)); open('peyton6/LICENSE.txt','w',encoding='utf-8').write(LICENSE); print(len(readme(n)))
