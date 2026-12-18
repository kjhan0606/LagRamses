# Small-scale gas velocities before and after the first zoom steps

Grammar 1779313 ran 6ac37cda on the original baryon-only GR seed
for QUMOND and on the LCDM seed. Both initial grids are at z = 99.
The two early snapshots have a = 0.01007596192292711. We use the
same comoving centres and radii in each grid. Radii below are proper
distances at the snapshot epoch, where one L14 cell spans 91.131 pc.

At each of 343 sites we subtract the volume-weighted velocity inside
1458 pc from that inside the stated radius. Each mean has normalized
weights proportional to (1 − r²/R²)³ inside R. The difference cancels
constant and linear flows. A quadratic field tests the second moment.
We read GRAFIC ic_velb components in km/s and convert momentum over
density from the snapshots using unit_l/unit_t in cm/s. All reported
RMS values are in m/s. The sites overlap and sample one zoom region.

| Radius (pc) | Q seed | LCDM seed | Q snapshot | LCDM snapshot | Seed vector cosine |
|---:|---:|---:|---:|---:|---:|
| 365 | 0.005823 | 446.11 | 0.006208 | 444.68 | −0.0263 |
| 729 | 0.004656 | 303.50 | 0.004964 | 302.91 | −0.0363 |
| 1000 | 0.003287 | 190.30 | 0.003505 | 190.12 | −0.0463 |

The cosine uses the dot product across all sites and components.
At 729 pc the ratio of Q to LCDM RMS changes from 1.534e−5 to
1.639e−5. The norm of the change in a v divided by its initial norm
is 7.89% for Q and 1.96% for LCDM. The two simulations differ in
background, gravity and initial perturbations. Neither the amplitude
gap nor the weak alignment isolates a gravity law. These filtered
peculiar velocities do not measure rotation speeds.

In summary.json the q and l rows compare snapshot to seed. The
a_velocity rows use a v. The seed and snapshot rows compare Q to LCDM.
vectors.npz contains physical velocities, site offsets in L14 cells,
and radii. See also the [gas force comparison](../peak_initial_force_1779165/).
