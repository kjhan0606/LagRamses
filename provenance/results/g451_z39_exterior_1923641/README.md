# QUMOND accelerations around two gas density peaks in Group 451

We measured the change in radial acceleration before star formation and
tested how well a uniform field describes the response to exterior mass.
The [figure](exterior.pdf) and [table](paired.csv) compare the QUMOND
outputs at redshifts 48.982 and 39. Both outputs come from the same
baryon-only zoom. No stars or sinks were present at either
output. The rings measure gravitational acceleration relative to a gas
peak. A negative value denotes outward peculiar acceleration. The
measurements cannot establish a circular speed or a galaxy RAR.

## Peak selection and changes in the measured acceleration

We located the maximum hydrogen number density in gas with a tracer
mass fraction above one half (`tag`) and within the 2,015 registered
parent cells (`full`). Each local angular momentum vector defines a ring plane. We
sampled 64 azimuths per ring at fixed proper radii. The table includes
8, 12, and 16 proper kpc, where both periodic meshes span at least
two cells per radius at each epoch. The native measurements at both
current peaks also pass the spatial cuts. The complete records include
1, 2, and 4 proper kpc for numerical checks.

The two tracer peaks lie 26.18 proper kpc apart when we convert
both comoving positions to proper distances at redshift 39.
The angular momentum vectors differ by 123.9 degrees. The two
measurements in the registered region use the same comoving centre,
and the vectors differ by 2.85 degrees.

At 8 proper kpc the magnitude of the outward acceleration in the
native AMR data grows from 1.888 to 2.001 in units of
$10^{-13}$ m s$^{-2}$ at the earlier tracer peak and orientation.
Choosing the new peak and axis gives 1.431 at redshift 39. Thus
the measured change switches from a 6.0 per cent increase to a
24.2 per cent decrease. Both periodic meshes give a 2.0 per cent
increase at fixed geometry and a 28.7 to 28.8 per cent decrease
after reselection. The sign of the temporal change also reverses
at 12 and 16 proper kpc. Every median points outward throughout.

The upper panels show signed radial medians on the native AMR grid. At
redshift 39 we first used the earlier comoving centre and axis and
then used the centre and axis measured at redshift 39. We subtracted
the acceleration at the chosen centre in each case. The first difference
measures evolution at fixed comoving centre, fixed axis, and fixed
proper radius. The second difference combines peak selection and
orientation. Neither comparison follows individual gas parcels.

## Uniform field approximation

We split the density contrast inside and outside a cube of side
one sixteenth of the periodic box. The side measures 46.32 proper kpc
at redshift 48.982 and 57.88 proper kpc at redshift 39. Each solve
uses the full periodic mesh. Let $g$, $g_I$, and $g_E$ denote the
inward accelerations from the full, interior, and exterior contrasts.
At each azimuth the nonlinear term is $C=g-g_I-g_E$. For a fourth
solve we added the exterior Newtonian vector at the peak uniformly
to the Newtonian field entering the QUMOND source for the interior.
The resulting acceleration $g_U$ gives the estimate $U=g_U-g_I$.

The lower panels show $100\,\mathrm{rms}(C-U)/\mathrm{rms}(C)$
around each ring. The denominator measures the nonlinear term.
The estimate of the full acceleration also needs $g_E$.
A periodic solve on the cutout alone changes the boundary conditions.

At both peaks and across both meshes the relative rms error ranges
from 0.058 to 0.304 per cent at redshift 48.982 and from 0.028 to
0.113 per cent at redshift 39. The percentages describe only
the nonlinear response of the pre-stellar gas. In the same
sample, the full periodic medians differ from the native AMR medians
by up to 4.49 and 3.79 per cent, respectively. The two periodic
meshes differ by at most 0.44 and 0.54 per cent relative to the
finer mesh.

The ordinary density terms cancel in $C-U$. We partitioned the
remaining effective density at the cube boundary. Each part gives
a radial acceleration through the second Poisson equation with the
periodic zero mode removed. We added the accelerations at each
azimuth to check the residual before computing the rms. Separate rms amplitudes do not
add linearly.

At the earlier and later epochs the rms from the interior residual
source exceeds the rms from the exterior residual source by factors
of 2.38 to 2.84 and 1.38 to 2.79, respectively. The sum recovers
the residual to within $3.72\times10^{-25}$ m s$^{-2}$ across
all sampled azimuths, radii, and meshes. The two Newtonian fields
add to within $7.12\times10^{-26}$ m s$^{-2}$. The partition
depends on the chosen window.

## Reproduction

Grammar job 1918681 read snapshot 1804835 and recovered all 434
entries shared with the [earlier mesh tables](../g451_parent_rings_1916772/).
The [earlier calculation](../g451_z49_exterior_source_1918681/) records
the source and numerical tests. Job 1918345 stopped when the comparison
used a force from step 621 as the expected value at step 779. The
[exception](failed_1918345.txt) concerns postprocessing only.

Job 1923641 read snapshot 1910324 after checking the earlier native
medians at step 621. We sampled the native forces again at step 779
in the earlier frame and compared each ring median with a separate
projection. All twelve tests passed. The two successful jobs wrote small tables
without new snapshots or backups. The [accounting](slurm.psv) gives
the execution times and peak memory.

Run `sha256sum -c bundle.sha256` in the result directory. Run
`python3 verify_tables.py | cmp - paired.csv` to check the paired
values and `python3 plot.py` with Matplotlib to regenerate the
figure. The original Slurm manifests also list inputs on Grammar.
The `z49_` prefix identifies files from 1918681. The two raw tables
are [step 621](z49_parent_rings.json) and [step 779](evolution.json).

In the CSV, `49` denotes redshift 48.982. The `g` columns give
periodic medians and `native` gives the medians from the AMR leaves.
Subtract `g49` from `g39_at_old_frame` to get `change_fixed` and
subtract `g39_at_old_frame` from `g39` to get `change_frame`.
`nonadditive` and `residual` give the rms of $C$ and $C-U$.
`inside` and `outside` give the separate rms amplitudes from the
effective density split. Accelerations use metres per second squared.
`residual_pct` gives the relative rms error in per cent.
