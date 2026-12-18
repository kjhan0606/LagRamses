# Long waves absent from the z = 99 parent

The registered 25 Mpc/h parent lacks Fourier modes below 0.251327 h/Mpc.
Grammar 1772822 integrated their contributions using the signed GR baryon
transfer and the MUSIC normalization from IC 1768731. The reference is
the actual field in [1772782](../peak_external_field_1772782/README.md).
The site was selected using the small box alone. These are ensemble
moments for the omitted band at that fixed position. They do not recover
its phases.

| Lower limit (h/Mpc) | Newtonian vector rms / a0 | Relative to box rms | Std. of inward acceleration / a0 | Relative to local inward signal |
|---:|---:|---:|---:|---:|
| 0.000011 | 0.16651 | 193.52 | 0.00031209 | 4.67 |
| 0.01 | 0.08628 | 100.28 | 0.00029318 | 4.38 |
| 0.05 | 0.02224 | 25.85 | 0.00022078 | 3.30 |
| 0.10 | 0.00794 | 9.23 | 0.00012977 | 1.94 |

The density variance per log k is 4π pnorm k^(3+ns) T_b² in the
convention of qumond_noise_replay.prediction. Multiplying by
[C/(h k)]² gives the vector variance in a0 units, where C is defined
in peak_external_field.py. The inward statistic takes half the
acceleration difference between opposite points along each
axis, then averages the three components. The radius is 0.390625
comoving Mpc/h. For wavevector direction u, its angular kernel is the
mean square of Σ u_i sin(k R u_i)/3. Direct angular quadrature agrees
with the spherical Bessel expression to 1e-11 relative precision.
Halving the log k sampling changes integrated variances by less than 1e-7
in relative terms. The small-radius Poisson limit gives 0.00031211 a0
for the widest band.

The longest wavelengths depend on the relativistic gauge and model.
The shorter bands still contribute appreciable differential forcing.
A uniform field alone cannot represent this spatial variation. These
linear Newtonian moments cannot be added directly to the nonlinear
QUMOND solution. No evolved halo or galaxy identification follows.
