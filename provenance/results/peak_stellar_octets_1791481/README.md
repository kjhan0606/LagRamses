# Why was there no black hole at the last output?

Grammar 1791481 used 1e65128d. It read the final particle coordinates,
masses and velocities of the [four-case comparison](../peak_birth_floor_1791459/).
The L7 threshold case that stopped at L6 had no stars. We measured
all other cases in aligned groups of eight cells. At each level we
count every star in the corresponding volume, including stars from any
other level. This gives an upper bound on the stellar density of a
subset assigned to that group. It need not reproduce the velocity
dispersion of that subset. There is no density interpolation here.

| Minimum birth level | Finest mesh | Group level | Largest star count | Maximum stellar density | Maximum component dispersion (km/s) |
|---|---|---|---:|---:|---:|
| 6 | 6 | 6 | 18 | 0.04150 | 45.66 |
| 6 | 7 | 6 | 13 | 0.02992 | 63.41 |
| 6 | 7 | 7 | 3 | 0.05554 | 28.67 |
| 7 | 7 | 7 | 3 | 0.05554 | 28.67 |

The criteria in kjhan_quenching at c457998a require a stellar density
above 0.1 in equivalent H nuclei per cm³ and a mass-weighted dispersion
above 20 km/s along at least one coordinate axis. The density is a
conversion of stellar mass per volume with the units routine. It is
not a gas density measurement. The maxima need not coincide. No group
passes the density threshold. This explains the absence of an eligible
site at the final output. The test does not reconstruct earlier orbits
or establish that the gas and Jeans criteria would otherwise pass.

The earlier job 1791478 failed to serialize a NumPy integer in its JSON
summary. The corrected run wrote an identical octets.csv and completed
all checks. Verify the small archive with
`sha256sum --strict -c artifacts.sha256`.
