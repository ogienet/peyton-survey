# Gravitational lenses: the last look

48 heavy galaxies, 16 on each of three sheets (`looks3/sheet_1.jpg` to `sheet_3.jpg`), in random order. Some are lens candidates that other teams have published, some are candidates of ours, some are galaxies that we think are no lenses. You are not told which is which. We want your honest judgment of each: our own finds go into a public list, and a wrong claim there would hurt.

Each galaxy has a yellow number and four pictures of the same patch of sky, 4.8 arcseconds wide (each picture is 190 pixels wide on the sheet, so 1 arcsecond is 39 pixels):

1. color (blue = brighter in Euclid's visible light, orange = brighter in Roman's infrared light at 1.46 micrometers)
2. what is bluer (white) or redder (black) than the galaxy itself
3. Euclid's picture with a smooth model of the galaxy taken off
4. Roman's picture with a smooth model of the galaxy taken off

The model is not perfect in the middle: white and black blobs within about 15 pixels of the center, and black lobes along a long galaxy, mean nothing. Thin regular rings close to the center in picture 4 come from the telescope.

For each galaxy decide what the light around it is:

- **4**: almost surely a lens: an arc that bends around the center together with a second image on the other side, or a ring
- **3**: probably a lens
- **2**: maybe a lens: it cannot be told from a neighbor galaxy, a spiral arm or a tidal tail
- **1**: more likely something else

Think of what else could make the shape: a spiral arm or ring that belongs to the galaxy (same color as the galaxy's outskirts, joined to it), an edge-on neighbor (straight, not bent, tapering at both ends), a tail or a shell from a collision, separate small neighbors. Say it when one of these fits better.

Write `looks3/answers.txt`, one line for each galaxy: number, grade, then at most 12 words of reason, for example

    7 3 thin blue arc on the left, faint image on the right
    8 1 straight edge-on galaxy

Look at every sheet with the Read tool. Open no other file of this folder but the sheets. Write no program that judges the pictures. When you are done, answer in at most 80 words: how many of each grade, and anything on the sheets that made judging hard.
