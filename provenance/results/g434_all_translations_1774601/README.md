# Initial conditions place Group 434 in a rarefying region in the baryon-only parent

Grammar 1774601 evaluated the same 15,116-cell window at all 16,777,216
integer translations in the periodic 25 Mpc/h box at z = 99. The FFT
correlations reproduced [the direct sums at 512 positions](../g434_initial_transport_1774599/README.md)
for the gas contrast and fractional mass rate in both GRAFIC fields.

| Gas input | Mean contrast in mask | Positions with lower contrast | Fractional mass rate per Myr | Positions with lower rate |
| --- | ---: | ---: | ---: | ---: |
| Baryons for QUMOND | −0.00038061 | 9,311 | −5.7545e−6 | 9,806 |
| LCDM baryons | +0.00458677 | 10,050,082 | +2.2169e−4 | 10,133,647 |

Only 0.0584% of all shifts have a lower initial mass rate in the
baryon-only input. The shifts overlap and share the same Fourier modes.
These ranks describe volume in one realization. They are not p-values.
The two mass rates have opposite signs at 5,733,776 translations.

## Why the sign differs

We split the gas contrast by integer Fourier radius before evaluating
the translated mean. The low band through radius one includes the tiny
box mean and the six fundamental wavevectors. The remaining modes form
the high band. Each row sums to the contrast at the registered position.

| Gas input | Box mean plus fundamental | Shorter wavelengths |
| --- | ---: | ---: |
| Baryons for QUMOND | −0.00037673 | −0.00000387 |
| LCDM baryons | −0.01736966 | +0.02195643 |

The low band supplies about 99% of the signed deficit in the QUMOND
input at this site. Its rank is identical in both inputs. Shorter waves
reverse the sign in LCDM. With the low band removed, 5,218,134 shifts
have a lower contrast in the baryon-only input. This split concerns the
mean over the mask. It does not assign a fraction of the later mass
change or of the nonlinear QUMOND force to a Fourier shell.

## Implications for a matched galaxy test

[The measured loss of gas](../g434_mask_growth_1774573/README.md) has a
precursor in the initial fields. Group 434 was selected in LCDM. Its
useful role is a numerical and environmental control. A shared seed
does not guarantee two forming galaxies at the same coordinates.
Compare initial contrast, convergence and long-wave content before
interpreting the subsequent evolution. Report collapse failures as
outcomes. Selecting only successful counterparts would bias the sample.
Use the independent fixed parent sites for population comparisons and
a Newtonian baryon control for the isolated gravity change. The GR
baryon transfer remains a phenomenological input to QUMOND.
