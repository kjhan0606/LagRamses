# W1 central cutouts for four LVHIS objects

Use the [IRSA AllWISE procedure](../mhongoose_w1_inputs/README.md) and the positions of LVHIS 30, 31, 66 and 75 in the [position table](../lvhis_1759922/screen.csv). Each centre returned one W1 tile. Keep gzip cutouts at 0.2 degrees, with filenames and hashes in maps.sha256. Only central light is studied. Do not extrapolate to a mass model.

Minimize the median absolute antipodal brightness difference over a square grid from −40 to +40 arcsec in both coordinates in 2 arcsec steps. For each of three sky annuli use 32 opposing directions at each radius separated radially by 4 arcsec. Retain all solutions including edge minima. This exploratory statistic uses unmasked flux. Do not choose the lowest score across annuli or treat the grid step as an uncertainty.
