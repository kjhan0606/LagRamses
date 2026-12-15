# UGC 07524 and a steady twofold flow

This is a test of the [synthetic velocity patterns](../sparc_transfer_1753861/README.md)
on ten previously selected six-ring geometries. It does not use
observed velocities. The two double-stride cases share the inner
triplet. No ring set counts as an independent galaxy or a new
validation target.

## Construction

Write the radial and tangential perturbations as U(R) sin(2θ)
and V(R) cos(2θ) with θ measured from the major axis. After
dividing by sin i their projected first and third cosine coefficients
are (V+U)/2 and (V−U)/2. The earlier exact kinematic imitation
sets both U and V equal to the circular perturbation B(R).

A stationary thin tracer with axisymmetric surface density Σ and
no sources instead requires (R Σ U)' = 2 Σ V. Fix the intrinsic
first harmonic to B at every radius. Then V = 2B − U and

    U(R) = 4 ∫₀ᴿ s² Σ(s) B(s) ds / [R³ Σ(R)].

We discard the singular central solution. The intrinsic third
coefficient is B−U. Requiring it to vanish identically would
force Σ B to be proportional to R, which does not describe the
localized injected bends. The integral is a local construction
with no outer boundary condition. In an exponential tracer its
continuation to arbitrarily large radii need not be bounded.
This tests continuity only. Momentum balance and a self-consistent
perturbing potential are not imposed.

We use the original circular Gaussian basis at widths 0.35 and
0.70 times the median within-triplet spacing. The profile tapers
linearly to zero inside 0.2 kpc. Surface density is either constant
or exponential with a 4 kpc scale length. The same tracer weights
both components in the Gaussian beam. We rescale the streaming
solution to match the convolved first-harmonic six-ring contrast
and subtract the circular model's own beam-induced third harmonic.
All velocities use a unit maximum absolute circular input on the
six radii. The ratio is this remaining third-harmonic contrast
divided by the beam-attenuated first-harmonic contrast.

## Results

Grammar 1756543 (014e99b4) reproduced all 120 untapered first-harmonic
gains to 1e-10. The largest change due to tapering was 8.77e-9.
Doubling the angular and beam quadratures and halving the radial
integration interval changed individual coefficients by at most 4.60e-7.

| Beam FWHM | Spacing | Circular gain | Excess third contrast | Ratio |
|---|---|---:|---:|---:|
| 10 arcsec | Adjacent | 0.639–0.757 | 0.509–0.678 | 0.792–0.895 |
| 10 arcsec | Double | 0.887–0.923 | 0.827–0.884 | 0.933–0.958 |
| 30 arcsec | Adjacent | 0.077–0.155 | 0.036–0.089 | 0.455–0.619 |
| 30 arcsec | Double | 0.398–0.516 | 0.278–0.399 | 0.696–0.774 |

The restricted steady solution leaves a nonzero third harmonic.
This does not prove identifiability at a finite set of observed
radii. A different radial function can change between samples.
The gains use synthetic velocities and give no detection significance.

[Contrasts](cases.csv) · [Ring harmonics](rings.csv) · [Summary](summary.txt)
