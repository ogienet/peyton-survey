# How strange are these galaxies?

The sheets in this folder (`sheet_01.jpg`, `sheet_02.jpg`, ...) show galaxies. Most pictures combine two space telescopes: Roman (near-infrared light, shown in orange) and Euclid (visible light, shown in blue). Both see equally sharply.

The top row of every sheet is always the same. It shows eight **reference pictures** with their grades, marked `4` `4` `3` `3` `2` `2` `1` `1` in yellow. Look at them again on every sheet before you judge the rest, so that your standard stays the same from the first sheet to the last.

Below the top row come 40 pictures, 8 in a row and 5 rows. Each has a white number in its top left corner; the numbers run on from sheet to sheet, so sheet 1 has 1 to 40, sheet 2 has 41 to 80, and so on. Some pictures are shown mirrored. The galaxy to judge is the one in the middle of its picture, together with everything that touches it.

Give **every** numbered picture a grade, from left to right and row by row. Leave out no number.

- `4`: striking. A long tail or arm, a big loop, a torn or strongly bent galaxy. Anybody would stop here.
- `3`: plain. The strange shape is clearly there, though it may be small, faint or simple.
- `2`: weak. Only a hint of a strange shape: short, blurred or faint. Also ordinary, straight or round galaxies that merely touch or cross each other and show no bend, tail, bridge or other sign that they disturb each other.
- `1`: not strange. Ordinary spirals (also with a bar, or with two regular arms), disks with a faint ring in them, smooth galaxies, straight edge-on galaxies, shapeless blobs, noise, stars and faults.

Straight thin lines that cross a picture or run through a galaxy, spikes of bright stars, round spots of one pure color, black dots, and large smooth arcs of light that belong to no galaxy come from bright stars or from the cameras. A line in pure orange or in pure blue is seen by one telescope only. If the strange form comes from such a line or from a star, the grade is `1`.

After the grades 2, 3 and 4 add the kind of shape: `ring` (a closed or nearly closed band around a darker inside), `loop` (a band that bends round a dark gap but stays open), `hook` (one long bent arm or tail with a free end), `s` (arms or tails at two opposite ends that bend in opposite senses, like the letter S or Z), `tail` (a head with one straight or nearly straight tail), `corner` (straight arms that meet at an angle, like V, L, T, Y or X), `bow` (the whole galaxy is bent, both ends point to the same side), `fan` (a wide sheet or plume of light, or shells), `chain` (three or more knots or galaxies in a row that touch), `other` (strange in some other way, for example two galaxies tearing at each other).

Do not guess how many of each grade there should be.

**How to work.** Look at every sheet yourself with the Read tool, and judge with your own eyes. Do not use any program to classify the pictures, and open no other folder. Go through the sheets one after the other and never open two sheets in one step. In each step do two things at once: save the line for the sheet that you have just seen, and open the next sheet. Save each line by appending it to your answer file with Bash, for example

echo 'sheet_01: 1 3 hook, 2 1, 3 2 corner, 4 4 tail, 5 1, 6 3 s, ... , 40 2 other' >> ANSWERFILE

(first the number of the picture, then its grade, then the kind). Each line must hold all 40 numbers of the sheet (the last sheet may have fewer).
