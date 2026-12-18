# Why common noise can give weak broad-band correlations

Grammar 1776034 reproduced the spectra, cross spectra and summary of
1776025 byte for byte. It grouped density modes by the exact squared
integer radius before combining them in the original bands.

For a shell s, let X and Y be summed squared amplitudes and C be
the real cross product, with both conjugates counted. In each band
the product of three factors recovers the normalized real cross spectrum.

* Radial overlap is sum(sqrt(X Y)) / sqrt(sum(X) sum(Y)).
* Absolute shell correlation is sum(abs(C)) / sum(sqrt(X Y)).
* Signed fraction is sum(C) / sum(abs(C)).

At mean k = 0.400 h/Mpc the initial correlation is -0.2155. The
three factors are 0.6160, 1.0000 and -0.3498. Negative shells carry
67.49% of absolute cross weight. This percentage weights the cross
spectrum and does not count modes. Strong alignment up to a sign
at each radius is consistent with using the same initial noise and
different signed transfer functions.

Near z = 49 the same factors are 0.8733, 0.2782 and -0.3044. Thus
the absolute alignment within shells has fallen even though the radial
power distributions overlap more. At mean k = 0.089 h/Mpc the absolute
alignment is still 0.9942. Absolute correlations have a positive sampling
bias for sparse shells. Do not treat these as detection significances.
The individual shells share one realization. Initial conditions, gravity,
background expansion and numerical evolution can all affect the comparison.
Jobs 1776035 and 1776036 add the Newtonian gas control and shorter
time steps, respectively, once their input checks finish.
