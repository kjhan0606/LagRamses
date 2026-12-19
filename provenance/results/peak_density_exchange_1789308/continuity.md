# Prediction from the initial gas flux

For comoving coordinate x in Mpc and physical peculiar velocity v in
km/s, the continuity equation for gas with no sources is

    dδ/dt = −div_x[(1+δ)v] / a .

Define the code clock by dτ = H0 dt / a². Holding the initial
supercomoving flux fixed gives the first-order prediction

    Δδ_pred = −Δτ a_i / H0 × div_x[(1+δ_i)v_i] .

The code reads each actual velocity payload, including the offset in
the exchanged branch. It evaluates the divergence on the L14 mesh
before averaging into blocks. With a two-cell guard on every face, the
second- and fourth-order centred derivatives need no periodic wrapping
of the subvolume. Each model uses the same window but its own initial
density. The elapsed code time is the sum of the first eight intervals
for the baryon-only runs and nine intervals for ΛCDM, checked against
the time in each checkpoint. The scaling has no free parameter.

We compare the difference of predictions for the two initial velocities
with Qs−Q and Ns−N. To test the shape and size of the induced structure,
we also compare B+Δδ_pred for the exchanged input with the ΛCDM output.
A correlation measures shape, while relative amplitude is the ratio
of norms. Relative distance is the norm of the prediction error divided
by the measured norm. These two derivative estimates do not reproduce
the hydro solver's numerical flux. They omit subsequent changes in
velocity, density, pressure and gravitational acceleration. Their
difference tests sensitivity to the derivative stencil only.
