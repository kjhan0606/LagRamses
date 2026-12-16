# HJM–wave force errors after the periodic Poisson correction

Grammar jobs 1766409_0, 1766409_1 and 1766416_2 evolved the
base 64 cubed rank-one, base 64 cubed rank-two and base 128
cubed rank-two arms. All used CPU build 1766355, the same
registered modes and fixed physical patch, coarse HJM quantum
pressure enabled, and two accepted fine substeps per parent
interval. The gas and FDM clocks match over 13 parent intervals
to a=0.0101. All six scheduled snapshots were written with no
backups. The initial submission of the finest arm stopped before
evolution because the template did not explicitly name the HJM
quantum-pressure option. The retry set the option explicitly and
reused the two completed coarse-resolution arms.

The read-only measurement in job 1766417 completed in 40 s with
exit 0. It projects gas and FDM mass onto a common 128 cubed grid
and reconstructs forces using a single periodic Poisson operator.
The RMS differences are relative to the matched uniform 256 cubed
run. The denominator is the final uniform force RMS in the same
region. Force change subtracts each model's initial force.

| Two-rank run | Initial RMS difference | Final RMS difference | Force-change RMS difference | Force-change 95th percentile |
| --- | ---: | ---: | ---: | ---: |
| Base 64 cubed, fine side of refinement interface | 0.6015% | 0.7102% | 0.1807% | 0.4056% |
| Base 128 cubed, fine side of refinement interface | 0.1672% | 0.5893% | 0.4737% | 0.7973% |
| Base 64 cubed, fine interface near an MPI split | 1.0578% | 1.2161% | 0.2276% | 0.3806% |
| Base 128 cubed, fine interface near an MPI split | 0.2927% | 0.8557% | 0.6271% | 0.9812% |

The fixed patch and bands have the same physical size at both
resolutions. The measured vector change error grows in the fine
interior as well as at the interface. The rank-one and rank-two
base 64 cubed runs agree in force change within 9.20e-14 of the
reference force RMS in every reported region. Thus the base 64
MPI decomposition changes the force at the numerical roundoff
level. The base 128 MPI-boundary statistics also include interface
error from the spatial method. The experiment does not isolate an
independent rank-induced error at base 128.

There were 1536 and 6144 remote coarse-fine faces per half-drift
at the two resolutions, and the maximum normalized half-drift mass
closure error was 9.70e-10. The maximum absolute change in total
wave mass was 8.89e-16 in code units. Mean density used by the
base and refined Poisson solves stayed equal at logged precision.
These agreements establish transport bookkeeping and rank
reproducibility on the lower-resolution grid.

The finer run meets the provisional absolute target of 1 per cent
for fine-interface force change. It fails the spatial contraction
criterion. A fixed-resolution time refinement can check whether
the error comes from the coupling interval or persists in the
spatial wave-fluid interface. The result applies to a smooth,
short, fixed periodic test with a specified quantum-pressure rule.
