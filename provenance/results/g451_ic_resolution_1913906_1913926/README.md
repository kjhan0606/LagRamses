# G451 sensitivity to the extra initial refinement level

The [L12 controls](../g451_l12_common_epoch_1913722_1913723/) use the shared
L13 hierarchy through level 12 and make level 12 the highest initial grid.
The comparison measures the effect of starting with the additional level
at the first scheduled epoch, (a=0.011699877790578905) ((z=84.470978)).
It checks that each pair uses the same binary and shared initial fields.
Both sets of runs can refine their grids during evolution.

For each model we compare the gas and tracer-weighted mass in the same
registered base cells. We compare forces at identical spatial positions,
centred on the L13 hydrogen density maximum within the 175-cell progenitor
intersection. The analysis subtracts the force at that centre from each
field. It reports the shell-averaged inward acceleration and the RMS
difference of the acceleration vectors. A shell has coverage at both
resolutions if its radius exceeds or equals twice the largest sampled cell
width and every sample falls outside the centre cell. These measurements
quantify early numerical sensitivity ahead of the galaxy comparison.

Grammar job 1913906 [replayed the comparison](replay.json) at this epoch
with the same archived snapshot on both sides for each model. The 2,015-cell
density difference and the acceleration-vector difference at all six radii
were zero in both models. The checkpoints include no stars. The replay took
30 seconds and wrote a compact report.

Grammar registrar 1913926 depends on controller 1912304. The controller
publishes the L13 evolution job IDs. The registrar checks those IDs and
registers the four-checkpoint comparison with the two common-input L12 jobs
1913722 and 1913723. The comparison requests two CPUs and 12 GiB for
30 minutes on Grammar. All of its outputs are derived analysis tables.
