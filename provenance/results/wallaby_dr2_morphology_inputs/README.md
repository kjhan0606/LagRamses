# WALLABY Pilot DR2 high-resolution imaging metadata

The public CASDA TAP query in morphology.adql retrieves positions,
ellipse dimensions and spatial bounding boxes for all 80 entries of
AS102.wallaby_pdr2_hr_catalogue_v01. The table comes from the
[high-resolution release](https://doi.org/10.25919/47tr-k441).
The nominal synthesized beam is 12 arcsec and the image pixel size
is 2 arcsec, as described in the [release paper](https://doi.org/10.1017/pasa.2024.91).
The catalogue names and coordinates are retained verbatim. No
velocity, frequency, line width, spectral profile or kinematic model
column was requested. The query uses the published H I detection masks
through the spatial metadata. The HIPASS-selected release is not a
representative galaxy sample.

The first-pass review uses catalogued morphology and positions only.
It requires more than 120 arcsec from all tracked prior positions,
one S4G counterpart within 120 arcsec with separation at most
45 arcsec, a sky bounding-box diagonal of at least 208 arcsec for the
40, 72 and 104 arcsec design, and a nominal beam divided by the H I
ellipse axis ratio of at most 32 arcsec. A second flag checks two
nominal deprojected beams per gap. The bounding box and ellipse are
proxies. Actual aperture coverage, beam orientation, blending,
photometric centring, and model discrimination need independent
evaluation on the maps before opening the velocities.
