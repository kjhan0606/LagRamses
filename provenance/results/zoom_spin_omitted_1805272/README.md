# Sensitivity of the initial gas angular momentum to the parent volume

A 25 comoving Mpc/h box excludes waves below 0.251327 h/Mpc.
We estimate the rms specific angular momentum that velocities in the
missing band 0.01 ≤ k < 0.251327 h/Mpc would induce at fixed gas
positions and masses. We use the baryon velocity transfer of each GR
seed at z = 99 and the normalization of the [actual zooms](../zoom_spin_waves_1805258/).
The table covers the full traced regions without padding. Magnitudes
are in proper kpc km/s. Each ratio divides an ensemble rms by a single
measured magnitude in the small box.

| Group | Q measured | Q missing rms | Q ratio | ΛCDM measured | ΛCDM missing rms | ΛCDM ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 434 | 0.002984 | 0.3928 | 131.64 | 1.7091 | 5.972 | 3.49 |
| 451 | 0.02039 | 0.3941 | 19.33 | 2.8220 | 5.884 | 2.08 |
| 470 | 0.10639 | 0.9945 | 9.35 | 13.4787 | 15.292 | 1.13 |

The large Group 434 ratio also reflects cancellation in the measured
vector. Restricting the band to 0.1 ≤ k < 0.251327 h/Mpc gives Q ratios
of 58.32, 8.56 and 4.14, respectively. The three regions share one
realization. Their missing waves would be correlated. The calculation
does not predict their phases, a correction to add to a rotation curve,
or a change in the final disc angular momentum. Larger volumes would
also change the density field, halo selection and subsequent evolution.
These comparisons motivate a volume test before interpreting the RAR.

## Calculation

Let x be the comoving offset from the gas centre of mass in Mpc/h,
u a unit wavevector, and C = 10/0.6736 the conversion to proper kpc
at z = 99. For a longitudinal velocity wave, the response per unit
velocity is C times the mass weighted mean of x × u exp(i k u·x).
A bulk flow cancels exactly. The isotropic vector variance is the
integral over d ln k of

    4π p F² k^(1+ns) T_vb(k)² C² ⟨|⟨x × u exp(i k u·x)⟩_gas|²⟩_u .

We integrate the cubic expansion in k explicitly using measured
level-12 moments through order four. An eight-point Gauss–Legendre
rule in cos θ and 20 uniform azimuths integrate the angular polynomial.
The linear term agrees with the isotropic trace identity for the second
moment tensor A, [3 tr(A²) − tr(A)²]/15. Halving the radial resolution
checks the transfer integrals. The pointwise remainder in the response
before multiplying by C is bounded by k⁴ max|x| ⟨|x|⁴⟩/24. Integrating
the squared bound and taking the square root bounds the absolute rms
error from truncation. In the full regions it is below 0.00076 for Q
and 0.050 for ΛCDM. This bound excludes uncertainty in cosmology,
the transfer functions, discretization of a periodic volume and sampling.

[All selections and cutoffs](omitted.csv) include the truncation bound,
the linear approximation and a same-phase cross moment between models
for the missing band. Grammar job 1805272 completed in 23 seconds at
revision 7a18de43c. The script checks the rms radii against the
[direct measurements](../zoom_inner_spin_1805225/). No fields were changed.
