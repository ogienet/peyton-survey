# What shape are these galaxies?

The sheets in this folder (`sheet_001.jpg`, `sheet_002.jpg`, ...) show galaxies. Most pictures combine two space telescopes: Roman (near-infrared light, shown in orange) and Euclid (visible light, shown in blue). Both see equally sharply. Each sheet has 40 color pictures, 8 in a row and 5 rows. Each picture has a number in its top left corner; the numbers run on from sheet to sheet, so sheet 1 has 1 to 40, sheet 2 has 41 to 80, and so on. Some pictures are shown mirrored.

The galaxy to judge is the one in the middle of its picture, together with everything that touches it.

Give **every** picture one word, from left to right and row by row. Leave out no number. The words:

- `ring`: a closed, or nearly closed, band of light around a darker inside.
- `loop`: a band of light that bends round a dark gap but stays open, or that hangs on one side of a galaxy like a handle.
- `hook`: one long bent arm or tail with a free end, like a J, a cane or a question mark.
- `s`: long arms or tails at two opposite ends that bend in opposite senses, with hardly any disk, so that the whole runs like the letter S or an integral sign.
- `z`: the same, but it runs the other way, like the letter Z or a mirrored S.
- `tail`: a head with one long, straight or nearly straight tail, like a tadpole or a comet.
- `corner`: straight, or nearly straight, arms that meet at an angle, like a V, L, T, Y or X.
- `bow`: the galaxy as a whole is bent like a bow or a banana, so that both ends point to the same side.
- `fan`: a wide sheet, plume or umbrella of light, or sharp-edged shells around a galaxy.
- `chain`: three or more bright knots or galaxies in a row that touch.
- `other`: strange in some other way, for example two galaxies that are plainly tearing at each other.
- `no`: nothing strange. Ordinary spirals (also with a bar, or with two regular arms), disks with a faint ring in them, smooth round or oval galaxies, straight edge-on galaxies, single shapeless blobs, noise, stars and faults.

This is a first look. A later look at larger pictures will be strict and will throw out the doubtful ones, but it sees only what gets a word here. So do not let anything slip: if you can see a bend, a tail, an arm on one side only, an angle, a loop or a row of touching knots, give it its word, also when it is faint, small or not perfect. Say `no` when there is truly nothing of the kind.

Straight thin lines that cross a picture or run through a galaxy, spikes of bright stars, round spots of one pure color, black dots, and large smooth arcs of light that belong to no galaxy come from bright stars or from the cameras. A galaxy whose tail or hook is only such a line gets `no`.

Add a mark right after the word where it applies:

- `!` when the shape is plain to see and there is no doubt about it, for example `hook!`
- `*` when it may be a gravitational lens: a thin arc, arcs or a ring of another color around a smooth yellow or orange galaxy and at some distance from it, for example `loop*`

**How to work.** Look at every sheet yourself with the Read tool, and judge with your own eyes. Do not use any program to classify the pictures, and open no other folder. Go through the sheets one after the other and never open two sheets in one step. In each step do two things at once: save the line for the sheet that you have just seen, and open the next sheet. Save each line by appending it to your answer file with Bash, for example

echo 'sheet_001: 1 hook!, 2 no, 3 no, 4 tail, 5 corner!, 6 no, 7 s, ... , 40 no' >> ANSWERFILE

Each line must hold all 40 numbers of the sheet (the last sheet may have fewer).
