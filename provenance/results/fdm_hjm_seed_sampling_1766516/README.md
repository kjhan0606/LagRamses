# Initial phase controls on the distributed HJM and wave mesh

Grammar build 1766507 used lagRamses revision 4e1fa220. The two
snapshot-free gates 1766515 completed successfully and the two
live comparisons 1766516 completed in 5 min 20 s each. All
input and artifact checksums passed. Each live comparison
writes one initial and one final snapshot with no backups.
The controls use the same fixed 128 cubed base grid, one refined
level, two MPI ranks, coarse quantum pressure, and the same 13
parent intervals as the registered job 1766416_2. The comparisons
end at a=0.0101. The transverse boundary option remains off.

The original distributed initializer copies the parent density
and unwrapped action into all eight refined cells. The controls
reconstruct the action using centered slopes at the fine-cell
centres. Mode 1 holds the fine density fixed up to roundoff.
Mode 2 also reconstructs density while preserving the parent
mean. Both modes leave the original parent fields and gas
unchanged. The largest observed oct density change after
averaging is 8.5e-16 in code units. The reconstructed seed
has a within-parent phase increment rms of 0.0303 rad compared
with roundoff in the original seed. The maximum predicted
phase offset after the initial fine-to-coarse complex restriction
is 1.95e-16 rad for phase alone and 2.70e-6 rad for phase and
density together.

| Fine-side interface force discrepancy | Original seed | Phase only | Phase and density |
| --- | ---: | ---: | ---: |
| Initial | 0.167157% | 0.167157% | 0.167157% |
| Final | 0.589317% | 0.173407% | 0.173407% |
| Force change | 0.473721% | 0.008012% | 0.008014% |
| Force change near the MPI split | 0.627115% | 0.013813% | 0.013815% |

Forces are reconstructed on the common 128 cubed grid from
volume-averaged densities. Every entry divides by the final
uniform 256 cubed rms force in the same band. The subcell density
redistribution in mode 2 leaves the projected initial force
unchanged at the precision shown. Each evolved-force comparison
subtracts its own initial force. The improvement follows from
the phase-only control. Adding density slopes after phase
reconstruction has negligible effect in this comparison.
The maximum total wave mass drift is 7.98e-16 in code units.
The test concerns a single smooth periodic patch and does not
validate HJM in galaxy discs, wave nodes, or moving refinement.
