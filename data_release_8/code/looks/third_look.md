# Are these galaxies really strange?

The sheets in this folder (`sheet_01.jpg`, `sheet_02.jpg`, ...) show galaxies. Most pictures combine two space telescopes: Roman (near-infrared light, shown in orange) and Euclid (visible light, shown in blue). Both see equally sharply, and nearly every real galaxy shows in both, so it looks white, cream, pale blue or pale orange, or deep orange when it is very far away or dusty. Each sheet has 48 color pictures, 8 in a row and 6 rows. Each picture has a number in its top left corner; the numbers run on from sheet to sheet, so sheet 1 has 1 to 48, sheet 2 has 49 to 96, and so on. Some pictures are shown mirrored.

The galaxy to judge is the one in the middle of its picture, together with everything that touches it.

Give **every** picture one of three verdicts, from left to right and row by row. Leave out no number.

- `yes`: the shape is really strange. You would show this picture to an astronomer as an odd galaxy, or as galaxies that disturb each other. Be strict with this word.
- `maybe`: something looks strange, but it is faint, small or blurred, or not much out of the ordinary.
- `no`: everything else. Ordinary spirals (also with a bar, or with two regular arms), disks with a faint ring in them, smooth galaxies, straight edge-on galaxies, single shapeless blobs, noise, stars and faults. Also two or three ordinary galaxies that only lie side by side or touch at their edges and show no bend, tail or other sign that they disturb each other, unless together they draw a striking figure.

What is not real: straight thin lines that cross the picture or run through the galaxy, spikes of bright stars, round spots of one pure color, black dots, large smooth arcs of light that belong to no galaxy, and flat round disks of noise. They come from bright stars or from the cameras. A line in pure orange or in pure blue is seen by one telescope only. If the strange form comes from such a line or from a star, the verdict is `no`.

After `yes` and `maybe` put the kind of shape:

- `ring`: a closed, or nearly closed, band of light around a darker inside.
- `loop`: a band of light that bends round a dark gap but stays open, or that hangs on one side of a galaxy like a handle.
- `hook`: one long bent arm or tail with a free end, like a J, a cane or a question mark.
- `s`: long arms or tails at two opposite ends that bend in opposite senses, with hardly any disk, so that the whole runs like the letter S or an integral sign, or like the letter Z.
- `tail`: a head with one long, straight or nearly straight tail, like a tadpole or a comet.
- `corner`: straight, or nearly straight, arms that meet at an angle, like a V, L, T, Y or X.
- `bow`: the galaxy as a whole is bent like a bow or a banana, so that both ends point to the same side.
- `fan`: a wide sheet, plume or umbrella of light, or sharp-edged shells around a galaxy.
- `chain`: three or more bright knots or galaxies in a row that touch.
- `other`: strange in some other way, for example two galaxies that are plainly tearing at each other.

Then add these marks where they apply, without a space:

- `+` when you see nothing that speaks for a link between the pieces, so that they may well be two or more separate galaxies, near and far, that happen to lie in one line of sight (for example two straight thin galaxies of clearly different color that cross).
- `*` when it may be a gravitational lens: a thin arc, arcs or a ring of another color around a smooth yellow or orange galaxy and at some distance from it.
- `!` for the most striking ones, three at most for each sheet.

The set is mixed. Do not guess how many of each kind or verdict there should be. Judge each picture for itself.

**How to work.** Look at every sheet yourself with the Read tool, and judge with your own eyes. Do not use any program to classify the pictures, and open no other folder. Go through the sheets one after the other and never open two sheets in one step. In each step do two things at once: save the line for the sheet that you have just seen, and open the next sheet. Save each line by appending it to your answer file with Bash, for example

echo 'sheet_01: 1 yes hook!, 2 no, 3 no, 4 maybe tail, 5 yes corner+, 6 no, 7 maybe s, ... , 48 no' >> ANSWERFILE

Each line must hold all 48 numbers of the sheet (the last sheet may have fewer).
