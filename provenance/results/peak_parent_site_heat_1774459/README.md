# Newtonian gas at the site of the failed QUMOND transport step

Grammar 1774459 registered the uniform AMR grids by position at the end
of step 621 of [the half-step Newtonian control](../peak_parent_nepoch_1773595/README.md).
All four GRAFIC density and velocity files matched the QUMOND replay byte
for byte. The lookup from grid centres to cell indices is bijective and
reproduced the coordinates of the target and its 26 immediate neighbours.

At a = 0.020007157295234, the specific thermal energy in cell (139,110,238)
is 0.47519737 km²/s². The neighbour median is 0.47519821 and the box
median is 0.47578913 in the same units. The cell ranks 11861 of 16777216
in ascending order. The minimum of 0.47515316 is at (143,124,226) and
agrees with the independent whole-box inventory from 1773624.

The target was selected by the earlier failure, so its rank is descriptive.
This control contains no CDM. The failed larger step would have ended
slightly later than this snapshot. No end state exists for that step.
