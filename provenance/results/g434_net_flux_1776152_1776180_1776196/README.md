# Uniform bulk flow on three periodic QUMOND meshes

Grammar 1776152 used the [corrected gravity source](../g434_global_mean_1776130_1776132/).
Job 1776180 relinked the gas update with the isolated net flux patch.
For each binary we ran 18 cases. An 8 km/s flow starts at z = 49
in the same 16 Mpc comoving box, either homogeneous or with a
cell-averaged cosine of amplitude 1e-8 and one period along x.
All cases took 32 steps of 0.02 in supercomoving time. Each base
resolution has a uniform mesh and two centrally refined meshes
with injection or minmod interpolation. All cases used HLLC.
No simulation snapshots or backups were created.

## Homogeneous gas

We restrict gas mass to the same 8³ cells before comparing scales.
The table reports the final density contrast RMS of the original
update and its ratio to the seeded run on the same mesh.

| Base | Uniform | AMR injection | Ratio | AMR minmod | Ratio |
|---|---:|---:|---:|---:|---:|
| 8³ | 0 | 3.782e-9 | 8.17% | 3.783e-9 | 8.17% |
| 16³ | 0 | 3.826e-9 | 7.68% | 3.847e-9 | 7.73% |
| 32³ | 0 | 3.874e-9 | 7.99% | 3.885e-9 | 8.02% |

The original update adds and subtracts flux contributions from
the full state. The diagnostic starts the update at zero, sums the
flux increments and adds the old state once before gravity work.
In all nine homogeneous reruns, the density range and maximum
force component were zero at every recorded epoch. This establishes
sensitivity to accumulation order in this test. The ratios above
compare separate runs and do not measure errors in seeded solutions.

## Seeded gas

Grammar 1776196 checked matching IC files, namelists, times,
gravity coefficients and leaf locations in each pair at all 33 epochs.
For each of the nine seeded pairs the largest volume-weighted RMS
change between the two updates was below 1.16e-7 times the original
final RMS. The maximum absolute mass discrepancy from initial mass
across both sets was 5.42e-14 in code units.

With the net update the relative RMS difference between seeded AMR
and uniform fields on the common mesh was 8.27%, 1.68% and 0.95%
for injection and 8.36%, 1.23% and 0.57% for minmod. Spatial
discretization therefore still matters after uniform flow is preserved.

This isolated patch requires one CPU rank, gas only, no pressure
fix and no additional energy fields. It is not installed in the
production hydro source. MPI flux exchange, particle and stellar
source updates, cooling, regridding and long zoom runs remain
untested with this summation order. The test cannot assign an error
to a galaxy rotation curve or explain the full Group 434 boundary signal.
