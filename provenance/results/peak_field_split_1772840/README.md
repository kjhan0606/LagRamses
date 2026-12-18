# Local uniform approximation for the short perturbation

Grammar 1772840 used [the embedded fields](../peak_embedded_1772825/README.md).
Write F for the signed inward acceleration from the periodic QUMOND solve,
S for the fixed short perturbation and L for the added long waves. We
measure the increment F(S+L) − F(L). Its ratio to F(S) ranged from
0.04936 to 0.09410 across all 16 signed cases at 256³. The increment
always pointed inward. At fixed density the corresponding Newtonian
increment is exactly independent of L by linearity.

For a second calculation we imposed the long-wave Newtonian acceleration
at the target as a uniform vector throughout one 25 Mpc/h tile.
We checked that the zero-field result in one tile agrees with the tiled
solution. The uniform calculation predicted the increment to 0.43% or
better in this example. It would miss the direct long-wave differential
force F(L) if used alone. Adding F(L) back gave the correct sign of the
total in every case.

The two initial seeds and their sign reversals were also solved at 512³.
The largest relative changes from 256³, measured against 512³, were
4.35e-6 for F(S+L), 5.04e-6 for the increment and 0.00777 for its
ratio to F(S). The larger change of the ratio comes from the isolated
short-wave denominator. The comparison uses identical band-limited
inputs. It does not test convergence of the native AMR evolution.

For subsequent parent selection, record both the external Newtonian
vector and the long-wave differential acceleration at the candidate
position. Validate this approximation with non-repeating small-scale
fields before applying it to a galaxy. The coordinates are fixed before
the long waves are drawn. No star formation or observed RAR residuals
enter this calculation.
