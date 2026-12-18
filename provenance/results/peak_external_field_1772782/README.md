# Sensitivity of the z = 99 parent to a uniform external field

Grammar 1772782 used the level-8 baryon contrast from 1768731 in a periodic
25 Mpc/h box. A Fourier Poisson solve gives the physical Newtonian peculiar
acceleration in units of a0 = 1.2e-10 m/s². We add a constant Newtonian
field, apply the simple QUMOND interpolation function and project the flux
onto nonzero longitudinal modes. This second Poisson operation removes the
uniform mode. The same projection reproduced the Newtonian gradient within
1e-11 of its rms. Both solves exclude Nyquist planes.

At (127,128,128) we took half the difference of the inward components
across each axis at offsets of ±4 parent cells (radius 0.390625 comoving
Mpc/h) and averaged over the three axes. With no external field this gives
0.00768822 a0 in QUMOND and 0.0000668703 a0 in Newtonian gravity.
The rms magnitude of the Newtonian field in the box was 0.000860434 a0.

| Imposed magnitude / Newtonian rms | +x | −x | +y | +z |
|---:|---:|---:|---:|---:|
| 1 | 0.264175 | 0.257834 | 0.251953 | 0.241360 |
| 10 | 0.085832 | 0.085630 | 0.083395 | 0.078710 |
| 100 | 0.030411 | 0.030404 | 0.029693 | 0.028185 |

Entries divide the three-axis mean by its zero-external-field value.
On identical input limited to Fourier radii ≤48, the zero-field mean
changed from 0.00770229 to 0.00768823 a0 between 128³ and 256³.
The four directions do not sample a probability distribution.

This test isolates nonlinear sensitivity. It does not measure the actual
long waves missing from this realization, their tidal gradients or their
time evolution. The result concerns an initial perturbation in the
phenomenological model, not a galaxy rotation curve or an AMR accuracy
test. A zoom comparison should vary the parent environment and measure
the differential acceleration in the same patch before interpreting
collapse times. Run sha256sum -c artifacts.sha256 here.
