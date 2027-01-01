# Separating changes in the QUMOND field during a G451 restart

The last QUMOND update to redshift 39 and the first solve after restart
provide a direct check at fixed time. Both have 48,640,530 leaf cells.
The [last publication](before.txt) of job 1910324 gives a volume rms
acceleration of 3.746211194010747 × 10⁻⁵ in code units. The [new
solve](after.txt) by job 1913546 gives 3.746211194010746 × 10⁻⁵.
The values differ in the final printed digit. Agreement in this scalar
does not constrain individual cell errors near a refinement boundary.

## What the analysis measures

The [source used for the zoom](../g451_qumond_energy_1913546/) stores
the negative gradient of the QUMOND potential on each leaf. The last
entry in each field record is the square root of the integral of its
squared magnitude over the unit box. The code also prints two residuals
and a balance check for the phantom source. These are independent of
the printed energy residual.

[Grammar job 1923910](jobid) covers 158 updates from step 621 to 779
and 113 from step 779 to 892. The second interval uses a fixed prefix
of a running log. The [analysis](../../tools/g451_field_growth.py)
checks the step numbers, mesh sizes, gas mass and common times before
comparing successive values. For each update the first change ends on
the old mesh at the new epoch. The second compares the old and new
meshes at that same epoch. The third measures the change after the
source update. The two intervals contain no stars or sink particles
in the sampled inventories.

To convert acceleration to m s⁻² we multiply by 0.01 times the RAMSES
length unit in centimetres divided by the squared time unit in seconds.
The conversion scales as a⁻³. The analysis reports the three increments
in the natural logarithm of this physical rms. Summing them recovers
the change between the first and last fields. This partitions changes
in one statistic along the actual numerical trajectory. It cannot
determine how the solution would evolve on a grid held fixed.

The second measurement reads the [first](../g451_pair_update_1890162/snapshots.txt)
and [second](../g451_pair_update_1923299/snapshots.txt) matched pairs.
One worker per cosmology checks the checkpoint digests and reads
the native leaf accelerations. The volume average weights each leaf
by its volume. For G451 we use the mass of tracer in each leaf,
including partially mixed cells. The analysis subtracts the vector
mean before forming the rms variation across the tagged gas. A
spatially uniform acceleration contributes zero to this variation.
The ΛCDM calculation uses the stored force, which can change on
[refresh](../g451_force_clock_pair_1900233/). The two models differ
in their matter distributions and their background expansion.
These measurements do not isolate a change of force law or establish
a galaxy rotation curve.

## Execution

The [five tests](parallel.txt) check time conversion, injection of a
mesh change, invalid or incomplete records, a spatially uniform force
offset and the exclusion of refined parents. Both processes reproduce
the serial calculation on the same two synthetic hierarchies. The
[submitted script](job.sbatch) matched the Slurm copy. At registration
the [allocation](settings.txt) was pending. It requests two CPUs and
3 GiB for at most 20 minutes, with lower priority than the production
runs. It creates no simulation outputs or backups. The analysis
directory is `/gpfs/kjhan/RAR_QUMOND/analysis/g451_field_growth_1923910`.
The submission record contains no measurement of the integrated grid
effect or of the tracer dispersion yet.
