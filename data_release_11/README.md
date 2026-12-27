# Peyton Survey, Data Release 11: moving stars and new lights in Reticulum, Euclid 2024 against Roman 2026

Version 1.0, December 27, 2026. Jason Peyton, ORCID 0009-0000-3123-2144, ogiebo@gmail.com.

The Peyton Survey looks for anomalies, oddities and curiosities in public space data. For this release we compared two pictures of the same field of 6.07 square degrees in the constellation Reticulum. ESA's space telescope Euclid took one in June and July 2024, NASA's Nancy Grace Roman Space Telescope the other on November 11, 2026, while it was being tested. We asked what had moved and what was new. The release holds 271 faint stars that move across the sky (Peyton-4243 to Peyton-4513) and 18 new lights beside galaxies that may be supernovae (Peyton-4514 to Peyton-4531). **Every find is a candidate. No professional astronomer has reviewed any of it yet.** Claude Opus 5.6, an AI model by Anthropic, designed and ran the search, looked at the pictures, wrote the programs and drafted the paper. Jason Peyton started the survey and set its goals.

**What is solid and what is not.** The motions rest on three dates: 2016 (Dark Energy Survey), 2024 and 2026. On 12,915 stars that Gaia has measured, the method gives Gaia's motions with a scatter of 1.2 thousandths of an arcsecond a year. What kind of star it is remains a guess from color and motion, because there are no spectra. The new lights are real lights in the pictures, but nobody has shown that they are supernovae. Ten of the 18 lie where Roman looked only once, and two or three of these ten may belong to the unexplained lights described below.

**A puzzle for experts.** The file `lights_without_a_home.csv` lists 23 new lights with no galaxy nearby. They look like stars and follow the drift of the telescope, but all lie in places that were visited only once, and they come in groups. Where a place was visited more often, the mosaics throw out what shows in only one visit. We think that they are made in the telescope or lasted only minutes to hours. They have no numbers. If you know the instrument, please have a look at them and write to us.

**Others were first for one of them.** Craig Vander Galien posted the pair of white dwarfs that Peyton-4370 belongs to on the index Skydex on December 15, 2026. The NOIRLab Source Catalog DR2 already has a good motion for 169 of the 271 stars, so for these we are not the first to measure it. @pmcao, Anna Cao and Alex Cao were the first to find faint moving stars by comparing Euclid with Roman, in another field, on December 11, 2026. We compared the finds with Gaia's Data Releases 3 and 4, the index Skydex, several new papers and our own earlier finds. SIMBAD did not answer, the Transient Name Server was not searched, and Romain Simon's list of 9,407 faint white dwarf candidates could not be compared as a whole. If you know of an earlier report, please write to us, and we will add the credit.

## How to cite

- Paper: Peyton, J. 2026, The Peyton Survey XI: 271 moving stars and 18 possible supernovae between Euclid's pictures of 2024 and Roman's of 2026, alphaXiv, https://www.alphaxiv.org/abs/2612.peyton-survey-11-moving-stars-new-lights
- Data: Peyton, J. 2026, Peyton Survey, Data Release 11, version 1.0.

## What is in here

| Folder | Holds |
|---|---|
| `paper` | The paper as a PDF |
| `tables` | The lists described below |
| `pictures` | One picture for each find, named by its number |
| `figures` | The four figures of the paper |
| `code` | The programs, and a notebook with the cells of this round |

## Tables

All positions are in degrees (J2000 axes). All magnitudes are on the AB scale. Motions are in thousandths of an arcsecond a year (mas/yr), toward the east (already multiplied by the cosine of the declination) and toward the north.

**`moving_stars.csv`**, 271 rows. One row for each star.

| Column | Meaning |
|---|---|
| `number`, `name` | Number of the find, and a name made from its position in Roman's picture |
| `constellation`, `ra_deg`, `dec_deg`, `position_date` | Position in Roman's picture, and its date in years |
| `kind` | `white dwarf candidate` (VIS − H below 0.45 and a reduced motion above 19), `red star` (VIS − H from 0.81 to 3.8), `very red star` (above 3.8, or no more than a trace in VIS), `star of unclear kind` (between the groups) |
| `in_list_because` | `fast` for 40 mas/yr or more, `pair` for a slower star that moves together with another one |
| `motion_mas_yr`, `motion_error`, `direction_deg` | Final motion, its error in each direction, and the direction, counted from north through east |
| `motion_east`, `motion_north` | The two parts of the final motion |
| `two_dates_east`, `two_dates_north`, `euclid_date` | Motion from Euclid's and Roman's positions alone (error about 4.3), and the date of Euclid's picture |
| `ten_years_east`, `ten_years_north`, `ten_years_error` | Motion from the position in the Dark Energy Survey (about 2016) and in Roman's picture |
| `own_center_east`, `own_center_north` | Motion from 2024 to 2026 with centers that we measured ourselves in the pictures, as a check |
| `magnitude_f146`, `magnitude_vis`, `magnitude_y`, `magnitude_j`, `magnitude_h` | Brightness in Roman's F146 and in Euclid's bands |
| `magnitude_g`, `magnitude_r`, `magnitude_i`, `magnitude_z` | Brightness in the Dark Energy Survey, uncertain for stars fainter than about 23.5 |
| `color_vis_minus_h`, `reduced_motion_vis` | Color, and reduced proper motion: VIS + 5 log10(motion in arcseconds a year) + 5 |
| `partner` | The star that it travels with (see `pairs.csv`) |
| `gaia_dr4_entry` | Number of the entry in Gaia Data Release 4, for the eight stars that have one there, all without a motion |
| `nsc_motion_east`, `nsc_motion_north`, `nsc_motion_error` | Motion in the NOIRLab Source Catalog DR2, where it is at least five times its error and agrees with ours |
| `listed_before`, `listed_link` | Who had posted it before |
| `euclid_object_id`, `des_object_id`, `roman_program`, `sky_cell` | The entries in Euclid's and the Dark Energy Survey's catalogs, the observing program and the cell of Roman's sky map |
| `older_picture_sigma` | How clearly the star shows in the pictures of the Dark Energy Survey, in units of the noise. Below 5 the motion is less certain (Peyton-4281 and Peyton-4388) |

**`pairs.csv`**, 17 rows. Pairs of stars with the same motion.

| Column | Meaning |
|---|---|
| `number`, `partner`, `distance_apart_arcsec`, `direction_deg` | The star, its partner, their distance on the sky and the direction from the star to the partner |
| `chance_pairs_as_good` | How many pairs as good as this one chance alone should give in the whole field |
| `kind`, `partner_kind` | Kinds of both |
| `motion_east`, `motion_north`, `motion_error`, `partner_motion_east`, `partner_motion_north`, `partner_motion_error` | Motions of both |
| `magnitude_vis`, `partner_magnitude`, `partner_magnitude_band`, `color_vis_minus_h`, `partner_color`, `partner_color_is` | Brightness and color of both, and what the partner's values are |
| `partner_parallax_mas`, `partner_parallax_error`, `distance_parsec` | Parallax of the partner in Gaia Data Release 4, and the distance from it, where the parallax is good enough |
| `speed_across_km_s`, `distance_apart_au`, `absolute_magnitude_vis` | What follows for the speed across the sky, the distance between the two and the true brightness of our star |
| `listed_before`, `listed_link` | Who had posted it before |

**`new_lights.csv`**, 18 rows. The possible supernovae.

| Column | Meaning |
|---|---|
| `number`, `name`, `constellation`, `ra_deg`, `dec_deg`, `seen_on` | As above |
| `grade` | `stronger` (seen in two or more visits, chance below 0.08), `fair` (one visit, chance below 0.03) or `weaker`. Peyton-4515 is only fair, because it lies near the middle of its galaxy |
| `magnitude_f146`, `share_that_is_new`, `share_error` | Brightness of the light, and how much of it was not there in 2024 (1 means all). `share_error` counts only the noise. The values are good to about 0.1, so some lie above 1 |
| `exposures_seen`, `visits_seen` | In how many single exposures and visits it shows clearly |
| `home_distance_arcsec`, `home_direction_deg`, `home_ra_deg`, `home_dec_deg`, `home_magnitude_h`, `home_euclid_object_id` | The likely home galaxy |
| `home_chance` | Chance that a random place lies so close to a galaxy at least as bright |
| `home_redshift`, `home_redshift_low`, `home_redshift_high` | Its redshift, estimated by Euclid's team from colors, with its range |
| `absolute_magnitude_if_there`, `absolute_magnitude_from`, `absolute_magnitude_to` | Absolute magnitude of the light in F146 if it is at that redshift, with the range |
| `listed_before`, `roman_program`, `sky_cell` | As above |

**`lights_without_a_home.csv`**, 23 rows. The unexplained lights, without numbers: position, brightness, number of exposures that show it, `visits_that_cover_it`, name of the `visit`, `detector` and place on it (`pixel_x`, `pixel_y`), nearest galaxy with the chance that a random place lies so close to one as bright, and `shift_against_the_stars_pixel`, the shift against the stars during the visit, measured for 21 of them.

**`slower_stars.csv`**, 843 rows. Stars that passed the same tests with 25 to 40 mas/yr. They have no numbers and were not looked at one by one. `test_value` tells how well the two motions agree (chi-square for two numbers, 12 was the limit).

**`test_on_gaia_stars.csv.gz`**, 12,915 rows. The test: ordinary stars with our motions from two and from three dates and Gaia's.

## Pictures

For a star, the picture shows the same piece of sky in 2016 (Dark Energy Survey, from the ground), 2024 (Euclid) and 2026 (Roman), and the cross marks its place in 2026. For a new light it shows Euclid's visible and infrared pictures of 2024, Roman's of 2026 and the older one from the ground, and the cross marks the light. North is up and east is left. Each part has its own brightness scale.

## Programs

- `cat11.py` reads Roman's lists of sources and finds their partners in Euclid's catalog. `mer11.py` reads that catalog.
- `dl11.py` fetches the older positions (Dark Energy Survey DR2, NOIRLab Source Catalog DR2), `gaia4.py` the motions of Gaia Data Release 4.
- `cute11.py` and `cutr11.py` cut pictures of the finds out of the mosaics of Euclid, the Dark Energy Survey and Roman.
- `l2cut.py`, `l2pix.py` and `pers.py` read Roman's single exposures: at a place in the sky, at the same pixels in the other visits, and for the afterglow of bright stars.
- `peyton_eleventh_round.ipynb` holds the cells of this round as they were run, with what they printed, without pictures. The matching, the tests, the search for pairs, the tables and the figures were made in these cells. Choices made by eye stand there as lists of numbers.
- They use `roman.py` and `pslib.py` from Data Release 1, `hats.py` from Data Release 2 and `euclid_tiles.json` from Data Release 8.

## Where the data come from, and terms

Pictures and measurements were made from public data of the Nancy Grace Roman Space Telescope (NASA, STScI, Caltech/IPAC), of Euclid Data Release 1 as served by the NASA/IPAC Infrared Science Archive, of the Dark Energy Survey (DES) and the NOIRLab Source Catalog as served by the Astro Data Lab of NSF NOIRLab, and of Gaia (ESA, Gaia DPAC). If you use them, please acknowledge these projects as they ask. Our own part, the lists, measurements, text, figures and programs, is under the license CC BY 4.0. The pictures contain Euclid data and are free for noncommercial use only (see `LICENSE.txt`).

## Known limits

- Nothing here is confirmed. No star has a spectrum, and only those that travel with a star that Gaia has measured have a distance.
- The list of stars is not complete. Stars faster than about half an arcsecond a year fall outside the match, and slow, faint ones drown in the errors.
- New lights are listed only if Roman's own catalog had an entry for them. Supernovae in the bright inner parts of galaxies are missing.
- We took no account of parallax, the yearly sway of near stars.
- Copies of one AI model did all the work, and they may share blind spots.
