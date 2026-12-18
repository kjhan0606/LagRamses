# A directly recomputed intermediate NGC 1672 warp

The [earlier continuous-halo analysis](../ngc1672_warp_halo_1777747/README.md)
compared a flat QUMOND source to flat and ±0.35 degree warped NFW sources.
Grammar 1777769 and 1777770 recomputed the source maps and three-dimensional
forces for +0.75 and +1.0 degrees. A minimax search using an interpolant of
those source fields suggested +0.6175 degrees. Grammar 1777832 then solved
the source and gravity fields directly at the rounded candidate. The
interpolant was used only to select a candidate. Grammar 1777837 repeated
the continuous halo search using each direct field.

| NFW source geometry | Best maximum projected-speed difference, km/s |
| --- | ---: |
| Flat | 0.9330–0.9337 |
| +0.35 degree warp | 0.5068–0.5078 |
| +0.6175 degree warp | 0.1932–0.1939 |
| +0.75 degree warp | 0.2033–0.2039 |
| +1.0 degree warp | 0.5544–0.5551 |

At +0.6175 degrees, the witness halo has M200 = 1.2736e13 solar masses
and c200 = 4.0544. Its three projected-speed differences from flat
QUMOND are approximately +0.1938, -0.1937 and -0.1938 km/s. The interval
on the best maximum difference is a numerical bound for halo mass and
concentration within the adopted range. It is not a bound over all warp
amplitudes or shapes. The selected candidate was informed by the preceding
force calculations and is exploratory.

The calculations use the same measured sky maps, M/L and fixed source
assumptions. The three-dimensional warp changes the source reconstruction
and local projection. The fields assume a periodic 192 kpc box and 250 pc
cells. Mean radial force defines an equivalent circular speed. The actual
gas dynamics, velocity covariance, beam, halo response and external field
are not constrained here. No observed velocities entered the calculation.
The analyst's later exposure to a kinematic summary is documented in
[the exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md).
Grammar 1777766 passed the synthetic projection, mass conservation and
planar-limit tests over the expanded amplitude range.
