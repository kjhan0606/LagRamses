# L8 force diagnostic before the failed eighth update

Grammar 1756127 (ee2cb68) compared the initial state and step 3 at
the same time step as [L7](../qumond_sevenfine_1756000/README.md).
The seven completed updates are used for the mass ledger only.
The [failure](../qumond_liveeight_1756061/failure.md) prevents a
final comparison. PREFIX_ONLY identifies this restricted scope.

Each reference uses the instantaneous L8 source. We compare mean
acceleration vectors in eight equal subcubes. The denominator is
the original L5 source's uniform 256³ RMS at the corresponding time.
The 512³ calculation replicates each source cell on the finer mesh.
The source change compares the two 512³ references from L7 and L8.

| Step | L7 vs 512³ | L8 vs 512³ | L8 reference shift 256³ to 512³ | Source change |
|---|---:|---:|---:|---:|
| Initial | 1.129% | 0.319% | 0.230% | 0 |
| 3 | 1.124% | 0.319% | 0.229% | 0.160% |

At step 3 the L8 bulk contribution is 0.0273% and the differential
contribution is 0.3176%. The largest subcube error normalized by
its own reference vector norm is 0.347%. The maximum absolute mass
drift through step 7 is 2.03e-14 or less in code units, including
the radiated fraction of accreted mass.

The 512³ reference shift is comparable to the remaining L8 residual.
These measurements do not bound the continuum error, establish gas
stability, or validate the location of a black hole seed. The eight
volume averages are not galaxy rotation curves.

[Norms](rms.csv) · [Vectors](vectors.csv) · [Log](summary.txt)
