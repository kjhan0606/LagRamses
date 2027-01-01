# How large is the initial change in G451 when short waves are removed?

The [zoom control](../g451_long_wave_control_1918915/) changes the
input transfer functions at redshift 99. A small error relative to the
entire field could exceed the change we intend to measure. We therefore
predict the long waves directly from the phase file and compare the
residual in the filtered run with the difference between runs.

## Independent prediction

We use the signed baryon density and velocity transfers in columns
3 and 12 of the 13-column CAMB file. The chosen initial conditions
have no CDM. The code reads the same white noise as MUSIC, forms its
unitary Fourier transform and applies the recorded normalization and
spectral index. For each nonzero mode of radius at most eight,
let $A_k$ denote this complex amplitude before applying the transfers.
Our reference density contrast is $A_k T_b(k)$. The velocity component
is $i k_j A_k T_{v,b}(k) v_{\rm fact}/k^2$, where the wave number
uses $h\,\mathrm{Mpc}^{-1}$ and the velocity conversion comes from the
original run log. We fit no phases, amplitudes or gradients to set these
coefficients. The [code](../../tools/g451_q_ic_contrast.py) checks all
four fields on the uniform grid before using the reference in the zoom.

## Matched cells

For each of the 2,015 traced parents, we evaluate the Fourier sum at
every child centre on levels 9 through 13. This gives 66,027,520 cells
on level 13. Each field has three measurements. We use the raw values,
then remove the mean in each parent, then remove the mean and all three
linear gradients in each parent. The calculation requires complete mask
coverage for both runs.

Let $F$ and $C$ be the full and filtered fields and $I$ the independent
prediction. We measure $\mathrm{rms}(C-I)/\mathrm{rms}(F-C)$ separately
for each projection. A vanishing denominator leaves the ratio undefined.
A value near or above unity means that the discrepancy from the reference
is comparable to or exceeds the change under study. This discrepancy
includes differences between the periodic and nested Poisson solutions,
sampling and interpolation. It does not uniquely identify spurious
short-wave power. A small ratio alone cannot establish a difference in
galaxy formation.

## Grammar jobs

[1918945](baseline.scheduler) uses the saved periodic fields from
1918871 and the original [L13 hierarchy](../g451_l13_ic_pair_1912083/).
Keep the full and filtered periodic fields until this analysis and
the pre-conversion test finish. [1918948](pair.scheduler) waits for
1918945 and 1918915. It checks the transfer table, configuration and
input digests, compares the same cells, and repeats the full-spectrum
measurements against 1918945. Each analysis requests one CPU and
12 GiB for at most 15 minutes. Neither job writes a new simulation
snapshot or backup. The [local tests](tests.log) use synthetic fields.
Both jobs were pending at submission.
