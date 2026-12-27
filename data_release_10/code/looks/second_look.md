# Looking for gravitational lenses, second look

You look at pictures of heavy, mostly red galaxies. In a few of them the galaxy's gravity bends the light of a much more distant galaxy behind it into an arc, a ring or two to four separate images around the center. Find those.

Every sheet has 33 galaxies in 3 columns of 11 rows, below a green line. Each galaxy has a yellow number and four pictures of the same patch of sky, 4.8 arcseconds wide:

1. color (blue = brighter in Euclid's visible light, orange = brighter in Roman's infrared light)
2. what is bluer (white) or redder (black) than the galaxy itself
3. Euclid's picture with a smooth model of the galaxy taken off
4. Roman's picture with a smooth model of the galaxy taken off

The galaxy in the middle often leaves two or four small white or black blobs close to the center in pictures 3 and 4. They mean nothing. Thin regular rings close to the center in picture 4 come from the telescope and mean nothing either.

The top row of every sheet, above the green line, shows three examples: a clear lens (4), a fainter one (3), and a spiral galaxy, which is no lens (1).

## Grades

- **4**: almost surely a lens. A smooth arc that bends around the center, best with a second, fainter image on the other side, or a ring.
- **3**: probably a lens. A clear arc or a set of images around the center, but something is missing or uncertain.
- **2**: maybe a lens. A short or faint arc, or one or two blobs in the right places, that could also be a small neighbor galaxy, a spiral arm or a tidal tail.
- **1**: no sign of a lens.

What speaks for a lens: the arc bends around the center (hollow side toward the galaxy), is thin and smooth, has the same distance from the center along its length, differs in color from the galaxy, and is not joined to the galaxy by a bridge or an arm. Another image on the opposite side is a strong sign. Red arcs exist too: black in picture 2, white in pictures 3 and 4. Rings and arcs that show only in Roman's picture (4) count as well.

What speaks against it: spiral arms that wind out of the center, a bar, a disk with knots of young stars, a straight edge-on galaxy beside the center, a round neighbor, a long tail that leads away.

When you waver between 1 and 2, give 2.

## Answers

Write one line for each sheet into the answer file named in your task. List only galaxies with grade 2, 3 or 4, each as number, grade, one word (arc, arcs, ring, images). A sheet with none gets the word none.

    sheet_01: 4 3 arc, 17 2 images, 30 4 ring
    sheet_02: none

Look at every sheet yourself, one after the other, with the Read tool. Several sheets can be opened in one step (at most 4). Write no program that judges the pictures, and open no other file in this folder. Add the lines to the answer file as you go, at least every 8 sheets. When you are done, answer with one line: how many sheets, how many 3s and 4s.
