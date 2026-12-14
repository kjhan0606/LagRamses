# DDO 154 independent observing epoch

[Hoffman et al. (2001), Section 3, Table 2 and Figure 11](https://arxiv.org/pdf/astro-ph/0107484)
report a VLA C-array session on 1998 December 24. The observing date
differs from the 2004 and 2005 AW605 sessions shared by [THINGS and
LITTLE THINGS](../ddo154_littlethings_inputs_20261202/README.md).
The independent acquisition gives a check on the reduction of the
same galaxy. DDO 154 remains a retrospective pilot.

Table 2 lists a spacing of 2.6 km/s for 128 channels. Section 3 describes
online Hanning smoothing, off-centre pointing, Arecibo zero-spacing
estimates and primary-beam correction. Use the 18 by 17 arcsec beam
of the robustness-one quantitative product in Section 3. The 18 by
13 arcsec beam in Table 2 corresponds to robustness zero. The reported
outer dispersion of 7 to 8 km/s can inform a line-width sensitivity test.
The estimate of 718 pc in equations 1 to 3 uses a spherical dark-matter
density inferred from the rotation speed. Do not use the estimate to
validate the 0.65 kpc exponential gas source or to select a gravity law.

The [source archive](https://arxiv.org/src/astro-ph/0107484) contains
three one-bit PNG panels absent from the PDF rendering. The original
files and PDF are in /home/kjhan/BackUP/rar/data/hoffman2001. The
[checksums](inputs.sha256) refer to that directory and the source tar
retrieved as src.tar. Extract fig11a.png, fig11ba.png and fig11bb.png
without resampling. The panels show rotation speed, inclination and
position angle. Circles indicate whole-disc fits and triangles denote
separate halves.

Run [the Grammar script](../../tools/ddo154_hoffman.sbatch) with a full
revision for a candidate table. The [detector](../../tools/ddo154_hoffman.py)
uses marker shape alone. The 27 search windows have approximate spacing
14.9 pixels. A pixel spans one arcsec horizontally and 0.2 km/s, 0.1 deg
or 2/15 deg vertically. Those scales describe the raster, not observational
errors. The detector retains up to four alternatives per column. Inspect
all three original panels at each radius before accepting any marker.
Keep missing or blended points explicit. Neither the ranking nor the
spread of candidates defines a likelihood.

For subsequent comparison, retain angular radii and the seven preselected
120 to 300 arcsec targets. Interpolate only within reviewed support.
Compare rotation to rotation, reporting both the published values and
the projected amplitudes V_rot sin(i) with the corresponding fitted
geometry. Do not transfer the Iorio pressure correction or errors to
the 1998 data. A projected amplitude alone cannot correct for a twist
of the line of nodes. Recovering the cube and its noise, masking and
beam model remains necessary for a joint gas and gravity analysis.
