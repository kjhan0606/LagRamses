# Verified threaded initial conditions for G451 L13

Grammar 1911887 repeated the complete G451 L12 pair with eight
OpenMP threads for density generation and a serial Poisson solve.
The generator time across both models fell from 45 min 38 s to
10 min 59 s. The largest relative L2 differences from the original
one-thread run were 3.25 × 10⁻¹⁰ for the GRAFIC fields and
6.11 × 10⁻¹⁶ for the white noise. The refinement masks were identical.
The [full comparison](comparison.json) includes the signed density,
velocity and displacement fields.

We submitted L13 production as job 1912083 using the executable
verified by this replay. The job uses one MPI task, eight CPU cores
and 384 GiB. The output consists of GRAFIC initial conditions at
redshift 99, with no new RAMSES dumps or backups. The job checks the
generated phase overlap against the previous L13 geometry audit before
building the QUMOND member from the shared noise.

| Job | Role | Prerequisite |
| --- | --- | --- |
| 1912083 | Generate the L13 IC pair | Verified phase audit and threaded replay |
| 1912084 | Make the common L12 input view | 1912083 |
| 1912085 | Prepare both hydro input layouts | 1912083 |
| 1912086–1912087 | Read the L12 ΛCDM and QUMOND inputs | 1912084 and 1912085 |
| 1912088–1912089 | Read the L13 ΛCDM and QUMOND inputs | 1912085 |

The [queue records](dependencies.psv) capture the new graph and
the [accounting record](replaced_jobs.psv) shows the cancellation of
the seven earlier pending jobs. Both ongoing G451 hydro integrations
continued under their existing job IDs.

The [common-cell comparison](../g451_shared_ic_fields_1913664/) measures
the actual change in the initial fields between the original L12
realization and the native L12 layer of the L13 calculation. For the
strict resolution comparison, job 1912084 will prepare the L12
truncation of the same L13 hierarchy.
