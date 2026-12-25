# The Peyton Survey: oddities in public space data

The Peyton Survey goes through public space data, from Voyager to Euclid and Roman, and looks for whatever does not fit: stars that change once and never again, galaxies with strange shapes, pictures unlike all others. This repository holds the lists, measurements, pictures, papers and programs of each round.

**Every find is a candidate. No astronomer has reviewed any of it yet.** The papers are on alphaXiv and have not been peer reviewed.

**Others were first for some of the finds.** Where we know of an earlier report, the columns `listed_before`, `first_report` and `first_report_link` name it. Please cite those people for these objects, not us. We could not read every list, so more may be known.

**Who did what.** Jason Peyton started the Peyton Survey and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), ran the searches, looked at the pictures, wrote the programs and drafted the texts. If you find a mistake, please write to Jason Peyton, ogiebo@gmail.com (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)).

## The rounds

| Round | Data release | What it covers | Finds | Paper |
| --- | --- | --- | --- | --- |
| The Peyton Survey | 1 | 28 stars that brightened once as if a gravitational lens had passed, 9 stars that dimmed or changed, 30 odd galaxies in the first public Roman pictures, 30 Voyager pictures | Peyton-1 to Peyton-67, pictures P1 to P30 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-unseen-lens-dusty-star-oddities) |
| The Peyton Survey II | 2 | 575 ring-shaped galaxies in Euclid's first data release | Peyton-68 to Peyton-642 | [alphaXiv](https://www.alphaxiv.org/abs/2612.peyton-survey-2-euclid-ring-galaxies) |

A number is never reused or changed once it is public. A find that turns out to be someone else's keeps its row, with the credit.

## Start here

- `peyton_catalog_all.csv`: every find so far, one row each, with position, what it is, how good the evidence is and who had it first. `data_release` says which round it comes from.
- `peyton_pictures.csv`: the Voyager pictures, with spacecraft, date and frame number.
- `data_release_1/` and `data_release_2/`: one folder for each round. Each has its own `README.md`, which explains every table and column, and the paper as a PDF.
- `data_release_2/pictures/`: one color picture for each of the 575 rings.

## Two to look at first

- **Peyton-1** (Gaia DR4 4379409552792501376) brightened by 35% in September 2017 while Gaia saw its position shift, as a heavy object passing in front would make it do. We estimate 2.0 solar masses for the lens (1.5 to 3.1), at least 0.8 of them dark. J. J. Kim reported the brightening first, and B. Jordan tested the star for a companion.
- **Peyton-2** (TYC 5360-1167-1) is a star with warm dust that keeps losing part of its light. It dipped in 2001, 2005, 2019, 2020 and again in late 2026. J. J. Kim reported it first. The next dip may come in the middle of January 2027.

## Releases

| Release | Date | Changes |
| --- | --- | --- |
| Data Releases 1 and 2 | December 24, 2026 | First version of both. The caption of picture P1 is corrected; the first paper still has the old wording |

Later rounds will be added here as new folders. Published files are not changed without a note in this table.

## Programs

Each `code/` folder holds the programs as they were run, with a notebook of the search. They need small changes to run elsewhere; the `README.md` of the round says which settings to make. Choices made by eye stand in the notebooks as lists of numbers.

## Sources

ESA Gaia DR4; ZTF, NEOWISE, WISE, 2MASS and the unTimely catalog through IRSA; ASAS-SN; ASAS-3; ATLAS (Peyton-1 only, from J. J. Kim, [doi:10.5281/zenodo.25308510](https://doi.org/10.5281/zenodo.25308510), CC BY 4.0); the Fermi Science Support Center; the Roman archive at the Space Telescope Science Institute; the Voyager pictures of the Planetary Data System's Ring-Moon Systems Node; Euclid Data Release 1 through the NASA/IPAC Infrared Science Archive; the NASA/IPAC Extragalactic Database.

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the lists, fits, figures, texts and programs. You may use and share them if you credit the Peyton Survey (Jason Peyton) and link to the paper. The measurements and pictures come from public archives, which ask for their own credit: Euclid pictures ESA/Euclid/Euclid Consortium/NASA, Roman pictures NASA, STScI, Caltech/IPAC, Voyager pictures NASA/JPL.
