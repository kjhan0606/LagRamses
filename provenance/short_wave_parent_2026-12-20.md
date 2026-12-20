# What do waves longer than 25 h⁻¹ Mpc contribute to early gas growth?

The [dwarf comparison](dwarf_gas_2026-12-20.md) suggested that a
small periodic box can change even the sign of the initial gas
contrast in the baryon-only seed. The experiment here removes long
waves before evolution in an existing 100 h⁻¹ Mpc volume. Within each
model we fix the cell size, periodic boundary, background, shorter
waves and executable. We do not compare two boxes with different
random phases. A filtered 100 h⁻¹ Mpc box still samples more
wavevectors than a periodic 25 h⁻¹ Mpc box.

## Paired initial conditions

Grammar [1794801](results/peak_short_ic_1794801/fields.json) started
from [the calibrated pair](results/peak_reference_ic_1781020/).
We zeroed the 250 nonzero Fourier wavevectors with kL/(2π) < 4.
Wavelengths of exactly 25 h⁻¹ Mpc remain. The filter acts on gas
contrast and peculiar velocity in both branches, and on CDM
displacement and velocity in ΛCDM. We used the original primordial
abundance fields. No rescaling restores the removed variance.

| Gas contrast at z = 99 | Original rms | Filtered rms |
|---|---:|---:|
| ΛCDM | 0.0432461 | 0.0425794 |
| Baryons for QUMOND | 0.00081929 | 0.00006393 |

All fourteen fields passed a read-back check against their rounded
values. An independent calculation used the original Gaussian seed
and signed density and velocity transfers. For 4 ≤ kL/(2π) < 64,
the largest relative rms difference was 1.46 × 10⁻⁶. The baryon-only
transfer uses GR at z = 99. The experiment cannot isolate a change of
gravity across branches because the two backgrounds, mass contents
and transfers differ.

## Run record

[QUMOND 1794825](results/peak_short_1794801_q_gate/summary.json)
and [ΛCDM 1794826](results/peak_short_1794801_l_gate/summary.json)
passed two steps with no dumps. Both have 256³ gas cells. The ΛCDM
run also tracks 256³ CDM particles. The largest QUMOND relative
gravity residual was 5.49 × 10⁻¹⁴. Both tests checked finite positive
internal energy after gravity work, gas and particle inventories,
the baryon fraction in the header and the Poisson solver.

The effective namelists are in
`/gpfs/kjhan/RAR_QUMOND/runs/peak_short_1794801_{q,l}_{gate,epoch}/effective.nml`.
Their [digests](results/peak_short_ic_1794801/staged.sha256) were
checked before launch. All four have noutput = 1, tout = 10¹⁰⁰ and
foutput = fbackup = 10⁹. The two-step runs use aout = 1.1.
Jobs 1794833 (QUMOND, 16 ranks) and 1794834 (ΛCDM, 8 ranks)
request a single HDF5 output each, about 3.4 and 5.2 GiB.
The QUMOND run stops at the first crossing of a = 0.020.
The ΛCDM run targets a = 0.02000715729523397. Both must reach
the same scale factor within relative tolerance 10⁻¹⁰. Each run
has a 10 GiB allowance. The filesystem reported 121 TiB available.

The uniform early-time calculation uses cooling, heating, metal
transport and stellar enrichment with the reference yield tables.
The checks assume no star or black hole population at this epoch.
Sinks, AGN, dust and radiative transfer are off. Production galaxy
simulations will need stellar and AGN feedback. These 100 h⁻¹ Mpc
parents cannot resolve a galactic rotation curve.

## What the original snapshots establish

[Grammar 1794839](results/peak_short_compare_1794839/sites.csv)
reproduced all 48 entries for the six fixed pilot sites, two models
and four radii in [the earlier comparison](results/peak_reference_aperture_evolution_1790291/).
For each model we formed the change of gas density contrast at fixed
comoving coordinates between z = 99 and z = 48.98. We split that
change into wavelengths above 25 h⁻¹ Mpc and the remainder.
The following entries are sphere averages over 33 cells within
0.78125 h⁻¹ Mpc. Positive values mean a net gain of gas inside the sphere.

| Initial peak | Evolution | Total change | Long waves in the change | Remaining change |
|---|---|---:|---:|---:|
| ΛCDM (l_PP) | ΛCDM | +0.078317 | −0.002954 | +0.081270 |
| ΛCDM (l_PP) | QUMOND | +0.004021 | +0.004549 | −0.000528 |
| Baryons (q_PP) | ΛCDM | +0.046385 | +0.002505 | +0.043880 |
| Baryons (q_PP) | QUMOND | +0.004898 | +0.002190 | +0.002708 |

The QUMOND gas mass rose at both sites. At the ΛCDM peak the long
component exceeds the entire increase. Across the 8,192 random
centres the long component and total change have the same sign
in [93.95 per cent](results/peak_short_compare_1794839/stats.json)
of the smallest spheres for QUMOND and 59.64 per cent for ΛCDM.
These overlapping apertures share a single realization. Advection
across their boundaries can change the mass without forming a bound
object. Both sites were chosen with positive initial compression
in the two models.

## Test of the initial long modes

Filtering the evolved change identifies where the power lies.
Long waves can also generate shorter waves through nonlinear
evolution. To measure the dependence on the initial long waves,
job 1794848 waits for both filtered runs to exit successfully. It
will compare the change from each run's own starting field against
the corresponding original change. It will also compare their short
components directly and measure the growth of new long waves in the
filtered runs. The same sites, radii and random centres enter both.
The two calibrated reference snapshots are 1781089 and 1781202.
The procedure checks their configuration, hashes and registered
scale factor. The [analysis script](tools/peak_short_compare.py)
reports Fourier intervals closed at the lower edge and open at
the upper edge.

No result above uses the new endpoints. The contrast between the
models does not establish a change to the RAR. That requires
galaxies, resolved accelerations and a comparison with observations.
