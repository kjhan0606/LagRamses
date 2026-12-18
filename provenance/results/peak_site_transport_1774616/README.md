# Initial gas transport at fixed parent positions

Grammar 1774616 used the original MUSIC fields in the 100 Mpc/h cube.
The positions came from [1773452](../peak_parent_sites_1773452/README.md).
Positive signs indicate local increases in gas contrast inferred from
minus the centered divergence of (1 + delta) times peculiar velocity.
We used physical cell lengths and Gaussian smoothing of width one cell.

| Sample | Both positive | Q only | LCDM only | Both negative |
| --- | ---: | ---: | ---: | ---: |
| Q gas peaks | 14 | 16 | 7 | 17 |
| LCDM total matter peaks | 6737 | 0 | 6873 | 0 |
| Uniform controls | 2145 | 1850 | 1852 | 2345 |

The raw and smoothed values at all 54 Q peaks match 1773009. Removing
wavelengths above 25 Mpc/h from the divergence changes the Q sign at
24 Q peaks, 6444 LCDM peaks and 3890 controls. All 54 Q peaks then have
positive Q rates. Filtering the divergence can differ from removing
long modes in the input fields before forming the mass flux.

In rates.npz the keys are sample, band, input, quantity. Rates have
units of inverse Myr. The full and no_long arrays use the discrete
Gaussian. The short arrays use the peak selection filter with integer
radii 4 through 112. The long arrays contain radii below four.
These rates describe initial gas flow. They give no collapse guarantee.
