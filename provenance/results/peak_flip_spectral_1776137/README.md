# Sensitivity of the initial QUMOND signal to spatial derivatives

Job 1776137 uses the original and sign-reversed z = 99 gas inputs.
The four bands in each array have integer mode radii [4,8), [8,16),
[16,32) and [32,64) in a periodic 100 Mpc/h box. The field is minus
the divergence of the acceleration. The finite-volume estimate uses
the native 256 grid and centred differences of the cell acceleration.
The Fourier calculation evaluates the divergence of the nonlinear
flux directly. It removes the native Nyquist planes and interpolates
the Newtonian gradient to the indicated grid before applying nu.
No new random modes enter the calculation. A linear Poisson identity
checks the sign and normalization on each grid.

The table compares the field before and after reversing long modes.
The last two columns give the RMS of the difference between numerical
methods divided by the RMS of the 512 Fourier reference for each input.

| Band | finite-volume r | Fourier 512 r | original | reversed |
|---|---:|---:|---:|---:|
| 4–8 | -0.75712 | -0.75772 | 0.38% | 0.38% |
| 8–16 | -0.94072 | -0.94075 | 1.70% | 1.69% |
| 16–32 | -0.85027 | -0.84866 | 6.60% | 6.52% |
| 32–64 | -0.56673 | -0.54336 | 23.76% | 23.10% |

The first two bands show little sensitivity to interpolation. The
384 and 512 Fourier fields differ by less than 0.002% there. The
shortest wavelengths require a separate resolution test before a
quantitative amplitude comparison. The 512 reference also samples
the nonlinear flux on a finite grid. These tests concern the initial
source in one box. They cannot establish convergence of a hydro run
or predict a galaxy rotation curve on their own.
