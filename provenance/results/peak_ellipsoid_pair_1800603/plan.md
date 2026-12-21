# Measuring the initial acceleration on a common mesh

[The traced region](peak_tier_source_2026-12-21.md) combines 41
CDM origins near z = 9 and the original 33-cell aperture. Use the
12-layer ellipsoid and preserve the previous L11 region. The two
models share the white noise. Their transfer functions and expansion
histories differ. In particular the QUMOND calculation has baryons
only and assumes a Λ background with a GR gas transfer function.

Grammar 1800336 runs lagMUSIC b5ad9fee at z = 99. Require byte
agreement of the two white noise files on each level, equality of
the two masks and absolute registration of the base field. Job
1800350 checks displaced CDM positions and the full cloud-in-cell
stencil for 13,107,200 sites across the 50 source cells. It also
checks all 7,153 parents in the wider L11 aperture, estimates the
buffered mass classes and compares the original footprints.
Job 1800374 stages the gas, primordial composition and tracers only
on success. It integrates the disjoint leaf volumes and checks that
all 50 source cells are covered at the finest level. These three
jobs generate or verify inputs only.

## Spherical control

Use three one-step runs from the same location before changing
the fine region. Read accelerations at z = 99 after the first
gravity solution and before the hydro update. Compare the following
fields in physical units.

- Q is the QUMOND solution for the gas-only input.
- N uses Newtonian gravity with the same gas, background and mesh
  as Q. The control disables the MOND-specific sequential sink
  seeding option. The measured initial state has no sinks.
- L includes both gas and CDM under Newtonian gravity.

Build 1800406 stopped on a QUMOND executable mismatch. The fixed
epoch tests rebuilt the object that writes the compilation date.
[Build 1800431](results/peak_ellipsoid_build_1800431/) used the
original compile command for this object. ΛCDM matched byte for
byte. For QUMOND the [comparison](tools/peak_ellipsoid_build.py)
omitted only the GNU build ID payload and random ifx filenames in
the symbol string table. The normalized SHA-256 values agree.
The isolated builds insert a [read-only diagnostic](tools/peak_ellipsoid_probe.f90)
in amr_step. They leave the production sources unchanged.

Each run uses nstepmax = 1, noutput = 1, aout = 1.1, tout = 10¹⁰⁰
and foutput = fbackup = 10⁹. A full dump would occupy about
7–12 GiB. We expect no snapshots or backups. Allow 8 GiB per run
for logs and force samples. Free space was 82.3 TB for L and Q
and 82.0 TB for N. Cooling, heating, stellar and AGN feedback and
enrichment are on. Dust and radiative transfer are off.

| Field | Job | Effective input |
|---|---:|---|
| L | 1800449 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_l_lXHeuyEZ/effective.nml` |
| Q | 1800450 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_q_pJ5YQh2Z/effective.nml` |
| N | 1800460 | `/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_n_sMjQF80t/effective.nml` |

## Measurement

Keep every L13 parent whose zero-based indices have residues
(1, 2, 0) modulo four. Include all eight children on L14. Select
the intersection defined by the original GRAFIC mask and exclude
extra ΛCDM buffer grids. Verify the complete address list, gas
density and acceleration units before comparing. A periodic sample
of octets can miss other mesh phases. These samples do not provide
independent galaxies.

Remove the mean acceleration over each region. Separately remove
the mean within each octet to probe changes over a single cell.
For each choice let D = Q − L, G = Q − N and B = N − L.
Check D = G + B and the corresponding squared norm including
the cross term. The projection of G onto D can lie outside [0,1].
Compare complete L13 layers inside the raw fine mask using
Chebyshev distance. Use 0–1, 2–7, 8–15 and 16 or more layers.
The distance measures a common reference boundary. The actual
buffered ΛCDM boundary can lie farther out.

The difference G isolates the change of the force law on the
same gas. B also depends on the different initial conditions.
An edge trend alone cannot establish numerical error. Changing
the zoom geometry can change the fine noise even with identical
seed numbers, so compare the overlapping source fields explicitly.
None of these pre-collapse accelerations measures a rotation curve.
