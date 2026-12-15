# LVHIS angular resolution outside the S4G match

Select every row in the [position screen](../lvhis_1759922/screen.csv) with an inclination, no prior positional overlap and no unique S4G match. For each filename in maps.sha256 remove the .head suffix and request bytes 0–2879 of the natural weighted integrated H I image from https://www.narrabri.atnf.csiro.au/research/LVHIS/data/LVHIS-mom0/ using curl --range 0-2879. Only the first FITS block enters. No intensity pixels, spectra or velocity maps are required.

Apply the same [spacing rule](../lvhis_na_inputs/README.md) as for the 18 earlier matches. Report the 32 arcsec beam cut separately from the wider exploratory grid. Require three rings on the 8 + 16k arcsec grid, at least one spacing from the centre and within the H I radius for the latter. Positive counts are upper bounds before tracer coverage, centre and stellar mass checks. Neither a catalogue nonmatch nor adequate angular resolution establishes independence.
