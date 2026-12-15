# Fixed-density refinement around a QUMOND black hole

Grammar 1755460 encountered a BiCGSTAB breakdown (status −10) on a nested
mesh. Job 1755472 at d3f0fc9 used sparse LU with the constant mode fixed
and retained the 1e-10 relative residual test. These are static solves on
the three [saved sources](../qumond_edges_1755381/README.md). Every child
inherits its parent density. The fixed cube of width 1/8 box is centred at
the exported body position. All accelerations use the actual overlap with
this cube. The reference integrates the 256³ periodic solution directly.

Each entry in the padding tuple sets the half-width of the L5, L6 and L7
regions respectively, in L5 cell widths with half a cell added. Leaf cells
intersecting these regions are refined, then faces are balanced. Entries
are relative vector differences in percent, normalized by reference magnitude.

| Padding | Leaves | Publication 6 | 11 | 16 |
|---|---:|---:|---:|---:|
| Original | 1016 | 8.49 | 8.40 | 8.26 |
| 2 | 1149–1212 | 1.56 | 2.41 | 2.37 |
| 4 | 1835–2073 | 1.99 | 2.10 | 2.05 |
| 6 | 3697–4096 | 1.84 | 1.81 | 1.75 |
| 6,2 | 4572–5608 | 2.08 | 1.50 | 1.51 |
| 6,3 | 6098–7680 | 1.02 | 0.88 | 0.88 |
| 6,4 | 8800–11096 | 0.76 | 0.74 | 0.74 |
| 6,4,2 | 15800–20413 | 0.65 | 0.53 | 0.54 |

The least expensive tested choice below one percent at all three times is
(6,4). Adding L7 reduces the discrepancy by 0.12 to 0.21 percentage points,
comparable in scale to the 0.13 percentage point change between 128³ and
256³ references. Improvement is not monotonic at fixed maximum level.
Moving a boundary also changes the solution throughout the domain. This
test neither isolates a local stencil error nor verifies time-dependent
mesh changes, disc-scale forces or observed RAR residuals.

[Accelerations, overlap weights and equation residuals](pad.json)
