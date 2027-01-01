# G451 production start and choice of a resolution control

The first completed hydro step distinguishes the two L12 initial conditions.
We compare the fraction of the gas mass tagged by the tracer in each box.
The [inventory check](inventory.json) uses the same expansion factor within
each gravity model. ΛCDM ends the first step at a = 0.01000903208 and
QUMOND at a = 0.01000947043. Their clocks and box mass units differ.

| Model | Original L12 | Common L12 | L13 | Original L12 excess relative to L13 | Common L12 relative difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 0.000450577378 | 0.000446917491 | 0.000446917491 | 0.8189% | 8.69 × 10⁻¹³ |
| QUMOND | 0.000449612713 | 0.000445945332 | 0.000445945332 | 0.8224% | 1.44 × 10⁻¹⁴ |

The last column gives a dimensionless ratio minus one. The original
L12 excess is present at the first step in both models. The
[initial phase comparison](../g451_l13_ic_pair_1912083/) also found
differences in the original shared modes. For the resolution test we
therefore use L12 fields [taken from the L13 inputs](../g451_l13_prepare_1914078/).
Agreement in the box totals alone cannot establish spatial agreement or
convergence of a rotation curve. The earlier L12 pair continues to provide
a separate comparison of gravity models within its own initial conditions.

## Live calculations on 2 January 2027 KST

Grammar job 1914121 repeated the first ΛCDM step of 1914115 with the
same executable, initial file list and paths. Only the step limit and
output time changed. The first reported gas and tracer masses, leaf
count and expansion factor match at the precision of the logs.
The first three updates produced 15 cooling records. The maximum
relative changes were 5.75 × 10⁻¹⁴ for the gas mass and 5.02 × 10⁻¹⁴
for the tracer mass. We counted 51,188,656 CDM particles and zero stars
and sinks in the merged lists through step 2. This is a box count.

Steps 2 and 3 averaged 223.31 s and 0.000901 in log expansion factor.
At this rate another 172 steps take 10.67 h. Adding 802.42 s for the
first three steps to the [Slurm start](queue.txt) places the solver
near z = 84.47 at about 13:36 KST. This short extrapolation excludes
staging, output and validation. Job 1915730 needs the four completed
L12 and L13 outputs.

The [separate ΛCDM integration](llf-visible.json) in 1913267 reached
z = 47.26 after 39 updates from the earlier L12 checkpoint. Its merged
lists contained no stars or sinks through step 810. We use particle
counts before AGN feedback because the lists after cooling can include
repeated entries. We use the cooling records for gas and tracer totals.

## Physics and reproducibility

The [audit](audit.py) checked seven effective inputs against the
[L13 pilot settings](../g451_l13_subgrid_contract_1914693_1914869/).
The L12 and L13 pilots, the new L12 ΛCDM integration and the two
original L12 runs towards z = 39 agree on 54 physics, sink and
enrichment settings and the hashes of four stellar population files.
Their logs show channel-resolved feedback and cooling initialization.
The pilots and new L12 run use HLLC with slope type 1. Both z = 39
runs use LLF with slope type 9. The comparison checks configuration.
It cannot measure feedback from stars or black holes before they form.

The [tests](tests.txt) replay the saved log prefixes and check the
different tracer slots, missing records and vector input fields.

```bash
runs=/gpfs/kjhan/RAR_QUMOND/runs
python=/home/kjhan/miniconda3/bin/python
"$python" -IsB verify.py -v
"$python" -IsB ../g451_llf_onset_1913267/audit.py "$runs" llf-visible.json | cmp - llf-visible.json
sha256sum --strict -c checksums.sha256
```
