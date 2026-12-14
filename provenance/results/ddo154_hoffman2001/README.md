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

## Identified visibility data

The [NRAO execution block](https://data.nrao.edu/portal/#/productViewer/AH656_1_51171.33575_51171.85311.exp)
is public historical VLA export data from project AH656, configuration C.
The [pointing search](pointing.adql) used a 0.5 degree cone around
DDO 154 and MJD 51170 to 51173. All 16 [target scans](pointing.csv)
match the DDO154S records in the [project query](ah656.adql). The
[full block](ah656.csv) contains 33 scans including three on 1219+285
and fourteen on 1328+307. The latter two names are the calibrators
1219+285 and 3C286 in the paper. Target coordinates in the archive
are approximately 193.483089 and +27.062370 degrees. The off-centre
pointing must remain distinct from the dynamical centre.

The target exposure metadata sum to 38,519.98 seconds, approximately
642 minutes. Table 2 reports 609 minutes. Retain the discrepancy of
33 minutes pending review of flags, scan boundaries and usable data.
The channel counts and widths are blank in these TAP records. Neither
the reported channel response nor usable integration time has been
verified in the visibilities.

Use the [NRAO TAP service](https://science.nrao.edu/facilities/vla/archive/scripted-access-to-the-nrao-archive)
for metadata. The following read-only example writes new response files
beside the originals. Check the archived responses separately.

```sh
sha256sum -c archive.sha256
python3 -B verify_archive.py
for name in pointing ah656; do
    curl -fsSG --max-time 150 https://data-query.nrao.edu/tap/sync \
        --data-urlencode REQUEST=doQuery --data-urlencode LANG=ADQL \
        --data-urlencode FORMAT=csv --data-urlencode "QUERY@$name.adql" \
        -o "$name.refresh.csv"
done
python3 -B -c 'from verify_archive import check,load; print(check(load("ah656.refresh.csv"),load("pointing.refresh.csv")))'
```

The [NRAO archive instructions](https://science.nrao.edu/facilities/vla/archive/index)
require web staging and email notification for the actual export.
No staging request has been placed. The visibility file and a calibrated
image cube are absent. Before any joint fit confirm the spectral setup
and velocity frame, inspect calibration and primary-beam attenuation,
and characterize the correlated channel noise and missing short spacings.
The publication used Arecibo information during imaging. Reimaging
the VLA data alone would test sensitivity to a different reduction.
