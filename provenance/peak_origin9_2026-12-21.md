# Where did the gas near the second QUMOND peak originate?

We follow a fixed initial region of the [100 Mpc/h parent boxes](peak_z9_contraction_2026-12-21.md).
The second QUMOND peak at z ≃ 9 was the densest site where all three
fitted principal rates stayed negative under the displacement and
mass tests. The gas within four cells there has about the mass of
seven thousand cells at the cosmic mean. At z = 99 we mark the
7,153 cells within 12 cell widths (4.6875 comoving Mpc/h) of the
same centre (15, 226, 88). Both runs use the same Cartesian indices.
The two baryon density fields differ, so the tag does not select
identical masses or individual atoms. We selected this target from
QUMOND. The comparison is exploratory.

We use the existing conserved passive scalar in slot 18. We initialize
its mass fraction to one inside the sphere and to zero outside. The
[writer](tools/peak_tag9.py) reads the extended GRAFIC header, checks
the cosmology and transposes the mask into z planes with x varying
fastest. It reads the planes back before launch. The expected mass
is the integral of (1 + δ_b) Ω_b / Ω_m over tagged cells in the unit
box. The two calculations normalize mass by different total densities.
Absolute code masses cannot be compared across the two backgrounds.

Both parents model pressure, cooling and heating and include stellar
sources and metal enrichment. They disable sinks and AGN on this
coarse mesh. They also disable dust and radiative transfer. Star
formation would change the tracer inventory and invalidate the
no-birth comparison. Each parent uses the executable and initial
conditions of its original untagged trajectory, adding only the
new GRAFIC scalar. All reported coordinates are zero-based.

## Two-step test

[Grammar 1798041](results/peak_tag9_check_1798041/summary.json)
verified eight inventories per model. The phases bracket mass return
and star formation for QUMOND, and stellar transport and cooling
for ΛCDM. In each calculation, all 32 quantities other than the tag
agreed with the unmarked reference to relative tolerance 10⁻¹⁰ and
absolute tolerance 10⁻¹⁸. The two steps end at different scale factors.
They test each implementation separately.

| Model | Initial mean density in sphere / cosmic mean | Tag mass in box units | Relative drift from first inventory | Final scale factor |
|---|---:|---:|---:|---:|
| QUMOND | 1.001308 | 0.000426909664 | 2.22 × 10⁻¹⁵ | 0.01001894 |
| ΛCDM | 1.013968 | 0.0000676618383 | 4.22 × 10⁻¹⁵ | 0.01012602 |

The initial mass estimate differs from the integrated value by
2.43 × 10⁻⁸ in relative terms in both runs. The QUMOND force rms
differs by 2.22 × 10⁻¹⁶ from the original measurement. Global agreement
at startup leaves the distribution of the scalar at late times open.

The [gate](tools/peak_tag9.sbatch) used the following input files.
Each requested no snapshots or backups. The time limit was 25 minutes.

* QUMOND 1798018 used 16 ranks and
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_q_SPVcu8Qf/effective.nml`.
  The earlier 1798010 stopped before launch when the wrapper expected
  a Python module in the wrong directory.
* ΛCDM 1798011 used eight ranks and
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_l_vySTOnAH/effective.nml`.
  The integration finished. The batch job failed because the wrapper
  omitted the --startup flag and required the limiter to activate
  during two updates. [1798041](tools/peak_tag9_check.sbatch) reran
  the checks on the original logs with the startup flag. It verified
  that the limiter report matched both the original file and the
  untagged reference byte for byte. The failed job record remains.

## Evolution to a common scale factor

The original [runs](tools/peak_origin9.sbatch) requested 16 GiB per rank
on shared Grammar nodes for up to 18 hours at revision a6b8a5fb. Each uses noutput = 1,
tout = 10¹⁰⁰, foutput = fbackup = 10⁹ and nrestart = 0. The total
expected snapshot size is 8.6 GiB. The allowance for all products is
20 GiB, with 96 TiB free at staging.

* QUMOND 1798055 uses 16 ranks and
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_q_oSa72QFt/effective.nml`.
  The output is due at the first crossing of a = 0.1 (about 3.4 GiB).
* Slurm cancelled ΛCDM 1798056 before launch after the untagged
  run 1795166 failed the [energy check](peak_lwide_2026-12-21.md).
  Job 1798873 at revision 55f965a0 depends on the replacement
  1798809. It uses eight ranks and 32 GiB per rank with
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_l_qmLCDOe5/effective.nml`.
  It requests one output at a = 0.10003091600664463 (about 5.2 GiB)
  and no backups. Available space was 89.4 TB when staged.

[Job 1798849](results/peak_tag9_l_1798849/summary.json) used the new
ΛCDM binary on the same mask for two steps. Its input was
`/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_l_ZtGjSYj6/effective.nml`.
The gas mass and energy matched the unmarked run in all eight printed
inventories. The largest relative change in the marked mass was
4.22 × 10⁻¹⁵. The [wide sums](results/peak_tag9_l_1798849/precision.json)
gave a maximum absolute energy residual of 1.43 × 10⁻²⁹. The committed
diagnostic rows also agreed with the earlier marked run. These checks
apply only to the first two steps.

The [endpoint analysis](tools/peak_origin9.py) checks mass through
all reported phases and compares density, momentum and energy on the
original Cartesian cells with the untagged solution. It reports
negative and excess scalar mass without clipping. At each of the
four QUMOND sites it divides the tagged mass in each sphere by
the total gas mass there and separately by the total tag mass in
the box. These ratios answer different questions. A small object
may receive all its gas from the sphere while capturing very little
of the marked gas. Any inferred origin is subject to numerical mixing.

## Initial overlap and final comparison

[Grammar 1798064](results/peak_origin_overlap_1798064/summary.json)
normalized each tagged mass field to unit sum and added the smaller
of the two weights in each cell. This overlap equals one minus
half the L1 distance. It describes spatial coincidence at fixed
coordinates. It cannot identify individual fluid elements.

| Width of block in parent cells | 1 | 2 | 4 | 8 | 16 |
|---|---:|---:|---:|---:|---:|
| Overlap at z = 99 | 0.983438 | 0.987771 | 0.991184 | 0.993605 | 0.995443 |

Both fields have exactly the same occupied cells at the start.
The rms distance from the selected centre is 9.258 cells in QUMOND
and 9.270 in ΛCDM. Initially the two-cell aperture contains 0.4614%
and 0.4666% of the respective tagged masses. The corresponding
fractions within four cells are 3.5930% and 3.5735%.

Slurm cancelled comparison 1798067 with its original dependency.
[Grammar 1798876](tools/peak_origin_overlap.sbatch) requires success
of 1798055 and 1798873. It checks both initial density fields and the
marker files byte for byte and repeats the initial measurement before
reading the two evolved fields. The comparisons use fixed blocks
aligned with the origin and periodic distances from the centre.
The overlap must increase or remain constant as cells are combined.
The implementation requires nonnegative masses and checks the enclosed
fractions against the separate runs. The initial analysis used 7765a961.
The follow-up uses 350b0168 with the same measurement code, one CPU,
8 GiB, 15 minutes and no new snapshots. The completed comparison follows below.

## QUMOND gas from the marked sphere at z ≃ 9

[Grammar 1798055](results/peak_origin9_q_1798055/summary.json) finished 1,448 steps in 9 h 32 min and saved its planned endpoint. The [epoch record](results/peak_origin9_q_1798055/epoch.json) reports scale factor 0.100030916, zero stars and zero sinks. The maximum relative drift of total tagged mass was 1.09 × 10⁻¹⁴. The diagnostic found zero negative tagged mass and zero mass in excess of the gas density. The normalized difference of the tagged and untagged density fields was 7.55 × 10⁻⁶. These checks do not measure scalar mixing between cells.

At the selected position (15, 226, 88), the initial sphere of radius 12 parent cells contains 7,153 cell centres. Its gas accounts for 82.46% of the final central cell, 70.54% of the gas within two cell intervals and 49.20% within four. Conversely, the two- and four-cell apertures capture 31.10% and 48.50% of the initial tag. The denominator of the first statistic is final aperture gas mass. The denominator of the second is total tagged mass.

Thus 29.46% and 50.80% of the gas in the respective apertures carries the complementary label from outside the centred initial sphere. For a target of 90% initial-origin coverage, uniformly increasing the resolution only inside that sphere cannot suffice if these parent transport fractions persist. A revised initial region would need gas sources outside it. The binary label gives their combined contribution without locating the incoming directions. The [initial fine-mass budget](peak_initial_mass_capacity_2026-12-21.md) further limits how much of the marked gas could have started on L14. The paired overlap awaits the independently evolved ΛCDM parent.

## Where the tagged gas ends up

The [ΛCDM parent](results/peak_origin9_l_1798873/epoch.json) completed
368 steps and reached a = 0.100030916, the QUMOND endpoint. We tagged
the same 7,153 initial cells in the two runs. At the position of the
selected QUMOND peak, the final radius-two aperture contains 31.10%
of all the initially tagged gas in QUMOND and 0.548% in ΛCDM. At
radius four these fractions are 48.50% and 3.643%.

The reverse question has a different denominator. Of **all gas now
in the radius-two aperture**, 70.54% came from within the initial
marked sphere in QUMOND, compared with effectively 100% in ΛCDM.
At radius four the corresponding shares are 49.20% and effectively
100%. Thus the same initial radius fails a 90% gas-ancestry criterion
in the QUMOND parent. The ΛCDM result covers the initial radius-12
sphere and gives no assurance that its much smaller L14 region
suffices. [Tracer mass and supply bounds](results/origin_budget_1800993/tracer.csv).

The normalized tagged mass distributions overlap by 98.34% per L8
cell at z = 99 and by 5.24% at the endpoint. Combining cells into
blocks 4 or 16 parent intervals wide raises the final overlap to
11.47% or 45.38%. This is the sum of the smaller normalized mass
in each block across the two runs. It depends on the comparison
scale, and does not measure the fraction of identical gas elements.
[Full scale dependence](results/peak_origin_overlap_1798876/summary.json).

The site was selected in QUMOND. It has no demonstrated counterpart
galaxy in ΛCDM. These are fixed-coordinate gas measurements in one
coarse realization with different matter contents, transfers and
expansion histories. They motivate separate origin tracing in each
model before choosing a shared zoom volume. The [exterior tracer
test](peak_exterior_directions_2026-12-21.md) measures the supply
from one initial direction in the QUMOND parent.
