# Gas mass in the two G451 resolution controls

The two L12 integrations that use the [L13 initial conditions](../g451_l13_prepare_1914078/)
reproduced the gas inventory from each model's [first step](../g451_l12_start_1914121/).
We checked 33 updates in ΛCDM and 13 in QUMOND. The largest relative
change in the tagged mass was below 3 × 10⁻¹³. The difference of about
0.82 per cent between the original L12 runs and the L13 runs was
already present at the first step. Gas transport in the intervals
checked here cannot account for that difference.

| Quantity | ΛCDM 1914121 | QUMOND 1914122 |
| --- | ---: | ---: |
| Expansion factor at last complete update | 0.01030156 | 0.01012385 |
| Largest fractional change in total gas mass | 8.95 × 10⁻¹⁴ | 2.00 × 10⁻¹⁴ |
| Largest fractional change in tagged gas mass | 2.80 × 10⁻¹³ | 6.75 × 10⁻¹⁴ |
| Initial gas mass fraction tagged | 0.000446917491 | 0.000445945332 |
| Stars and sinks in the box | 0 and 0 | 0 and 0 |

The [measurements](pair.json) compare each model to its own first
inventory. RAMSES records the ΛCDM reference before the first gas
update and the QUMOND reference after it. For ΛCDM we counted particles
in the merged lists at the start of update 32, with numbering from
zero. The 165 cooling entries account for the leaf cells on levels
8 through 12. In QUMOND we counted particles after the star formation
routine on update 12. All 16 ranks began with an empty particle list.
The calculation used the same executable, stellar population files,
initial fields and physics settings as the QUMOND reader test.

For QUMOND we checked 169 pairs of box integrals before and after
cooling. RAMSES visits levels 20 through 8 on each update. Only levels
8 through 12 changed the total gas energy at the precision of the logs.
The sum after each level agreed with the input to the next level.
The largest relative residual across both Poisson solves in 27 field
records was 9.65 × 10⁻¹⁰. This measures convergence of the discrete
solves. It places no bound on force errors at refinement boundaries.

The two samples end at different redshifts. We use them to check mass
conservation within each calculation. A test of spatial convergence
at redshift 84.47 still needs four validated outputs.
[Grammar job 1915730](jobs.txt) waits for these L12 runs and the
two L13 runs, 1915476 and 1915477. The original L12 calculation
uses separate initial conditions.

## Reproduce the sample

The script verifies the saved byte counts and hashes of all 24
rank logs. It discards any unfinished update and reads no HDF5 data.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB verify.py -v
sha256sum --strict -c checksums.sha256
```
