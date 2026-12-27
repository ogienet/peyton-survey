# Which of these galaxies bend the light of a galaxy behind them?

A heavy galaxy can bend the light of a galaxy far behind it. We then see the background galaxy as a thin arc bent around the heavy one, as a ring, or as two to four images around it. This is a gravitational lens. We are looking for new ones. Real ones are rare here, so most pictures show none.

The sheets in this folder (`sheet_01.jpg`, `sheet_02.jpg`, ...) show galaxies. For each galaxy there are **three pictures side by side**, all of the same piece of sky, 6 arcseconds wide, with the galaxy to judge in the middle:

1. **Color.** Near-infrared light from the Roman telescope in orange, visible light from the Euclid telescope in blue.
2. **Euclid alone,** in gray, brightened so that faint light shows.
3. **What is left in Euclid's picture after the red light of the middle galaxy has been taken off.** White is light that is bluer than the galaxy, black is light that is redder. Most lensed galaxies are blue, so their arcs are white here. A few are red and dusty: their arcs are orange in the first picture and **black** in this one, and they count just as much. The very center of this picture is always disturbed (black and white spots within about a fifth of an arcsecond); that means nothing.

The number of a galaxy stands in the top left corner of its first picture. **The top row of every sheet is always the same:** four examples with their grades in green, `4`, `3`, `2` and `1`. Look at them again on every sheet, so that your standard stays the same. The numbers below the top row run on from sheet to sheet, seven rows of four galaxies, so sheet 1 has 1 to 28, sheet 2 has 29 to 56, and so on. Some pictures are shown mirrored.

Give **every** numbered galaxy a grade, from left to right and row by row. Leave out no number.

- `4`: a lens, almost surely. A smooth, yellow or orange galaxy in the middle, and around it a thin arc of another color that bends around it together with a second image on the other side, or a ring, or three or four images in the right places. The arc is concave toward the galaxy and has one distance from it along its length.
- `3`: probably a lens. One clear, thin arc bent around a smooth galaxy, or two images of the same color on opposite sides of it, or a small ring close to the center.
- `2`: possible. Something bent or blue lies beside the galaxy, but it may as well be a spiral arm, a companion, a tail or a chance neighbor.
- `1`: no lens. Spiral galaxies with arms (arms start at the galaxy, wind outward and are often on both sides), disks with a ring of young stars that is wide and patchy, galaxies that collide, straight tails, round blue neighbors without any bend, smooth galaxies with nothing around them, stars with spikes, and noise.

What tells a lensed arc from a spiral arm: the arc is thin and smooth, does not reach the center, keeps its distance from the center, has another color than the galaxy (nearly always bluer), and the galaxy itself is smooth and round or oval.

After grades 2, 3 and 4 add one word for what you see: `arc` (one arc), `arcs` (an arc with a counter-image or a second arc), `ring`, `images` (two or more separate spots around the galaxy).

Do not guess how many of each grade there should be.

**How to work.** Look at every sheet yourself with the Read tool, and judge with your own eyes. Do not use any program to classify the pictures, and open no other folder. Go through the sheets one after the other and never open two sheets in one step. In each step do two things at once: save the line for the sheet that you have just seen, and open the next sheet. Save each line by appending it to your answer file with Bash, for example

echo 'sheet_01: 1 1, 2 1, 3 3 arc, 4 1, 5 2 images, 6 4 ring, ... , 28 1' >> ANSWERFILE

(first the number of the galaxy, then its grade, then the word). Each line must hold all 28 numbers of the sheet (the last sheet may have fewer).
