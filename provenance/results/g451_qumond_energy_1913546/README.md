# G451 QUMOND energy output at step 822

In [the log excerpt](step822.txt) from Grammar job 1913546, RAMSES
prints zero potential energy and an energy residual of 0.999. The
composite solver bypasses the accumulator used for these two diagnostics.
Consequently the reported residual cannot measure total energy drift
in this calculation.

The [binary digest](binary.sha256) matches the executable from
`g451_qdirect_reader_1897171`. The five [object digests](objects.sha256)
match both that build and its parent `peak_morton_1793072`. We used
the [compiled paths](compiled.txt) in the latter build and recorded
[their source digests](source.sha256). Line numbers refer to those files.

1. In `patch/cuRamses/adaptive_loop.jaehyun.f90`, line 149 clears
   `epot_tot` before calling the level integrator on line 189.
2. In `patch/lagRamses/amr_step.jaehyun.f90`, lines 539–553 select
   composite gravity. The other branch calls `force_fine` on line 685.
   That routine normally increments `epot_tot` on line 217 of
   `patch/cuRamses/force_fine.kjhan.f90`.
3. In `patch/lagRamses/qumond_composite_runtime.f90`, lines 70–97
   solve for the Newtonian field, construct the phantom density and
   solve for the QUMOND field. Lines 356–364 report the volume integral
   of the squared potential gradient under a square root. The routine
   does not update `epot_tot`. Lines 602–621 apply the endpoint kick.
4. Lines 255–266 of `patch/cuRamses/update_time.f90` still use the
   cleared quantity in the energy diagnostic.

All three field records labelled 822 report a nonzero gradient norm
near 4.88e-5 in code units. The maximum solver residual across both
equations is 8.20e-10 (tolerance 1e-9). The largest absolute net
phantom source divided by the integral of its absolute value is
2.76e-15 (limit 1e-12). The third record requires no further iterations.

These checks cover one step. They establish neither the accuracy of the
force near refinement boundaries nor energy conservation. A separate
energy audit would have to account for gravity, expansion, gas transport
and source terms. No change was made to the running solver.
