# Gas confinement in the first paired G451 outputs

The [earlier catalogue](../g451_well_history_1918986/) uses the
original L12 zooms. [Grammar job 1920312](registration.txt) applies
the [same physical criteria](../../g451_gas_wells.md) to the
matched L12 and L13 initial conditions. At the first common epoch,
the four writers target an expansion factor of 0.011699877790578905
(redshift 84.47). They cover ΛCDM and QUMOND at each resolution.
Job 1915730 checks the initial fields and outputs before this
[analysis](../../tools/g451_well_resolution.py) can run.
The original zooms and the pending long-wavelength control are
separate samples.

## Comparing sites

We restrict the native states by volume to the level-12 grid.
For each of the 2,015 registered parent cells, we ask which child
centres have full coverage in both apertures in all four runs.
When this common volume is empty, the comparison is inconclusive.
At partial coverage, counts refer only to the sampled subset.
The output also gives each run's full list of peaks and aperture
measurements. Matches must be unique before the common volume cut.
A competing neighbour outside that volume can make an association
ambiguous.

At a given epoch the two routes from an L12 ΛCDM peak to its L13
QUMOND counterpart must identify the same peak. We report the
independent matches within each cosmology even when this condition
fails. The comparison tests spatial association. Gas crosses the
registered volume and need not have the same material origin.

At the next scheduled epoch (z near 71), we will use a second
comparison in each cosmology. A site must match between resolutions
at each time and between times at each resolution after advection
to the midpoint in conformal time. The four links must connect the
same sites. A partial restart cannot replace a scheduled epoch.
The saved ΛCDM force can lag the gas, so the code lists its matches
as provisional. Even a synchronized match identifies confinement
only at two sampled times. A rotation curve still requires a
stellar system and resolved rotating gas.

## Registration and tests

Grammar accepted the [batch script](../../tools/g451_well_resolution.sbatch)
with two CPUs, 20 GiB and a one-hour limit. It writes no snapshots
or backups. Revision `01280c31fab71d246c9055e451c5dab866d49df8` matches
the [stored script](spooled.sha256). The [upstream record](before.psv)
identifies the four writers. The observer waits for their verified
comparison and does not control either integration. The output directory
will be `/gpfs/kjhan/RAR_QUMOND/analysis/g451_wells_epoch_1920312`.

The [16 tests](tests.log) cover artificial potentials, AMR restriction,
HDF5 ordering, force timing, incomplete coverage, ambiguous and
inconsistent matches, and the different manifest layouts of first
outputs and restarts. The tests supply no evidence for a G451 detection.
Only the first epoch is registered. To measure the next epoch, use
the same revision and arguments `REV z71 COMPARISON_JOB 1920312`
once the actual z71 comparison job has been assigned. Require successful
completion of both measurements and check the original four writer
IDs in the lineage.
