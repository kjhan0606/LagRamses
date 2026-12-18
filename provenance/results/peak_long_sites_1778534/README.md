# Newtonian control for growth after reversing long waves

Grammar 1778534 compared runs 1776097 and 1778488 from z = 99 to
a = 0.020007157295234. It checked the executable and every initial
field against the [QUMOND pair](../peak_long_sites_1778533/). The
namelists differ only in use_mond. This control contains no CDM.

For both solvers we reverse the initial density and velocity modes
with wavelengths above 25 comoving Mpc/h. F measures the change in
density contrast from the full initial spectrum. L measures the change
when the shorter initial modes are absent. Both changes use Fourier
radii 4 to 112 and a one-cell Gaussian. The score is
1 − sum((F − L)²)/sum(F²). A zero prediction scores zero.

| Fixed sample | Count | Newtonian score | QUMOND score |
|---|---:|---:|---:|
| Random sites | 8192 | 0.00086 | 0.92668 |
| LCDM peaks | 13610 | 0.00058 | 0.92778 |
| QUMOND peaks | 54 | 0.00124 | 0.44820 |
| Selected pilot sites | 6 | −0.00030 | −0.71460 |

The contrast at random sites suggests much stronger generation of
shorter waves from long modes in the QUMOND calculation. A score
compares predictions with each solver's own full run. It does not
measure a fraction of independent fluctuations. All sites share one
periodic volume and the sample labels indicate the original selection.
Resolution effects and sensitivity to the sign of the input remain
important. This experiment tests neither galaxy rotation nor a
cosmological LCDM prediction.
