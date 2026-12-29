# Where is the densest gas in the G451 volume?

No cell in the seven available outputs passes the density threshold for star
formation. This result includes the gas outside the high-resolution region.
In the three paired outputs the densest ΛCDM gas lies inside the original
G451 region. In all four baryon-only QUMOND outputs the densest gas lies
outside it. The two calculations can therefore probe the same location
without following the densest gas in both models.

## Density before the spatial cuts

Grammar job 1884299 read the [seven snapshots](snapshots.txt) without
evolving the gas or writing another snapshot. For each leaf cell we used
the number density in the star formation routine and the threshold
`max(1 cm⁻³, 200 × mean cosmic hydrogen density)`. The second term sets
the threshold at all four epochs. Parent cells with children carry no
additional weight. Densities in the table are proper densities in cm⁻³.
Percentages divide each maximum by the threshold at that output.

| Redshift | Threshold | ΛCDM maximum | % | QUMOND maximum | % |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 84.471 | 24.03668 | 0.195265 | 0.812 | 0.120587 | 0.502 |
| 71.082 | 14.41769 | 0.126114 | 0.875 | 0.073935 | 0.513 |
| 58.832 | 8.24562 | 0.079297 | 0.962 | 0.046802 | 0.568 |
| 48.982 | 4.80687 | pending | — | 0.035611 | 0.741 |

The [cell counts and maxima](coverage.json) separate the 2,015 fixed
comoving parent cells from the rest of the box and independently split
each region at a tracer fraction of 0.5. All leaves in the fixed region
exceed that tracer fraction. At redshift 48.982 the QUMOND maximum is
0.023950 inside the region and 0.023980 over all tagged gas. The global
maximum is 1.482 times the cosmic mean. The proper density falls with
expansion even as the ratio to the mean grows.

Removing the tracer or level cut alone would yield zero eligible cells
on these meshes at these times. The density cut precedes the temperature
test, so this count gives no estimate of the amount of cold diffuse gas.
The audit cannot resolve gas below a cell scale or exclude transient
dense gas between outputs.

## The same location in two coordinate systems

The ΛCDM maxima occur on level 12. The QUMOND maximum occurs on level 8
at box fractions (0.744140625, 0.916015625, 0.150390625) in each output.
At redshift 48.982 this cell spans about 2.90 proper kpc, compared with
0.181 proper kpc on level 12. A direct comparison of the peak densities
would mix gravity, initial conditions and resolution. The level-8 cell
will still be a maximum if all finer cells are averaged by volume onto
that grid, since no average can exceed the largest leaf density.

The [phase check](../g451_trace_ic_models_1802002/phase.json) matched
all 16,777,216 base-grid white-noise samples after periodic translation.
For zero-based xyz indices, MUSIC adds the [G451 shift](../g451_trace_ic_models_1802002/report.json)
to the parent index modulo 256. Subtracting that shift and then applying
the [original parent shift](../qumond_g434_ic_1763070/zoom.json) gives

    (190, 234, 38) − (−110, 98, 56) ≡ (44, 136, 238)   mod 256
    (44, 136, 238) + (−50, 119, 10) ≡ (250, 255, 248)  mod 256

The [original level-8 density and velocity hashes](../qumond_g434_ic_1763070/artifacts.sha256)
match the [uniform parent inputs](../g434_qumond_parent_target_1766830/inputs.sha256).
At redshift 48.916 this [uniform calculation](../g434_qumond_parent_target_1766830/)
placed the largest density contrast at (250, 255, 248) for Gaussian widths
of one, two and four cells. The position also passed a [periodic translation
test](../g434_qumond_parent_translate_1767144/). This comparison concerns
position only. The uniform parent and G451 share phases, differ in mesh
and integration, and reach slightly different epochs.

The [earlier peak-centred grid](../qumond_peak_l13_ic_1768731/registration.json)
uses a shift of (81, −7, −111). In those coordinates the maximum at
redshift 49 lies at (125, 129, 127). The [initial peak](../g434_parent_peak_registration_1766875/registration.json)
at redshift 99 lay at (127, 128, 128), a separation of 2.45 parent cells.
The [environment check](../peak_l13_environment_1772693/) found an initial
ΛCDM underdensity at the centre of that earlier grid. The six fundamental
Fourier modes accounted for [99.831 per cent](../peak_l13_environment_1772693/peak_l13_modes_1772722/summary.json)
of the initial baryon-only density variance in that 25 h⁻¹ Mpc parent.
The location gives a useful control for target selection. It supplies
neither an independent volume nor a galaxy, rotation curve or RAR measurement.
Using it to study galaxy formation would first require a converged collapse
history and a measurement of where the gas came from at late times.

## Verification

The [batch script](job.sbatch) ran the [diagnostic](../../tools/g451_sf_coverage.py)
at the [recorded revision](revision.txt). It checked each simulation's
completion marker, snapshot checksum, executable and effective namelist.
The leaf volumes sum to one box. The gas masses, selected volumes, tagged
counts and peak densities agree with the earlier measurements within the
tolerances in the script. The [artifact manifest](artifacts.sha256)
covers the compact outputs. The [inputs](inputs.sha256) and
[source records](sources.sha256) refer to the original Grammar directories.
