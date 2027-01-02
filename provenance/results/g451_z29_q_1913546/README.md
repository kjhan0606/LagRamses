# G451 QUMOND at redshift 29

[Grammar job 1913546](accounting.psv) completed 180 coarse steps in
23,092 seconds on 64 CPUs. The [checkpoint](checkpoint.sha256) contains
49,116,852 leaves and occupies 10,989,900,008 bytes. The [writer](summary.json)
found no stars, stellar births or black holes in the simulation volume.
The [independent check](clock/summary.json) by job 1923278 found no
stellar particles to age. The elapsed proper time was 92.768 Myr.
The relative difference from integrating the model expansion was
3.56 × 10⁻⁷. These tests cover the clock and particle counts. The
[separate analysis](../g451_q29_kinematics_1924009/) measures gas motion.

The peak hydrogen number density in tagged gas fell from 0.01224 cm⁻³
at [redshift 39](z39.json) to 0.005107 cm⁻³ at redshift 29. To separate
the change from dilution by cosmic expansion, we multiply each peak by
the cube of the scale factor. The [resulting ratio](measured.json) is
0.989. This comparison allows the peak to move and does not follow a
single gas element. The calculation uses a baryon-only background with
a cosmological constant. The change cannot be attributed to the gravity
law alone.

The [forecast](projection.json) uses the last four and twelve complete
updates before the shortened output step. At 130–131 seconds per update,
the next 102 steps to redshift 24 would take 3.74–3.76 hours including
the estimated overhead. This forecast excludes queue time and the wait
for the [matching ΛCDM output](../g451_z29_transfer_1924292/). At the
recorded accounting time job 1923828 was pending. The controller requires
both outputs before launching the next pair.

Run `python3 -IsB verify.py` here to reproduce the density ratios and
check the archived records against their manifests. The writer and clock
manifests refer to the original Grammar directories. The local bundle
covers the small files. The snapshot checksum comes from the writer.
