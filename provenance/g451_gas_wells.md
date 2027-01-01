# Gas confinement in the G451 zooms

We want to know when the first gas concentrations persist in the region
that produced G451 in the collisionless parent. At a density maximum, the
bulk acceleration of the whole region can be much larger than the
differential gravity that confines gas. We therefore examine the local
potential in an accelerating frame. [Stücker, Angulo & Busch
(2021)](https://arxiv.org/abs/2107.13008) describe this choice of frame
for collisionless structures. We use an enthalpy criterion for gas and
test a finite region. The choices below define an exploratory measurement
for this project. They precede inspection of its gas well catalogue.

## Site selection and resolution

Use the 2,015 [registered parent cells](results/g451_region_history_1860287/)
in both cosmologies and both initial spectra. These coordinates describe
a fixed comoving region. Gas can cross it. Restrict finer AMR leaves by
volume to level 12, with spacing \(25/4096\) comoving Mpc/h. Average mass,
momentum, thermal energy and kinetic energy densities separately so that
unresolved velocity dispersion contributes to the energy. Average the
stored potential and force by volume. Never interpolate coarser leaves
into the search. Count missing coverage and measure the common footprint
of each pair.

Average the gas density over a cube of three cells on a side. A candidate
site must exceed the mean baryon density of its cosmology and every other
smoothed value within four cells along each coordinate. The central cell
must belong to the registered region. Require full resolution of the
smoothing windows of all neighbours. At each maximum, examine cubes with
half-widths of eight and twelve cells. At redshift 49 these extend about
1.45 and 2.17 proper kpc along each axis. An incomplete cube gives an
inconclusive measurement. The test cannot resolve separate substructure
inside one level-12 cell.

## Potential and gas motion

Let \(\mathbf r\) be proper displacement from the peak. The gas within
two mesh spacings defines the mass-weighted peculiar velocity \(\mathbf v_0\)
and gravitational acceleration \(\mathbf g_0\). In this frame evaluate

\[
  \psi = \Phi(\mathbf r)-\Phi(0) + \mathbf g_0\cdot\mathbf r,\qquad
  \psi_{\rm p}=\psi-\frac{\ddot a}{2a}r^2.
\]

Take \(\Phi\) from the native gravity solution, including the QUMOND
response to external matter where applicable. Subtract the uniform
acceleration only after solving the field equation. Use the
[background of each run](results/g451_background_acceleration_20270101/)
for \(H\) and \(\ddot a/a\). Requiring confinement in both potentials
prevents homogeneous deceleration alone from creating a detection.

For each potential \(U\), raise a trial energy until cells with \(U\)
at or below that energy connect the peak to a cube face. Paths may
cross a face, edge or corner. The threshold \(B_U\) is the smallest
maximum potential along any such grid path. It measures escape to
the chosen boundary. There is no assumption about the potential at
infinity. Require the deepest point connected to the peak below this
threshold to lie within two cells of the gas maximum.

For the ideal gas with \(\gamma=5/3\), compare the specific enthalpy
and kinetic energy with the two barriers. A cell passes if

\[
\frac{1}{2}\left(|\mathbf v_{\rm pec}-\mathbf v_0+H\mathbf r|^2+
                  \sigma_{\rm sub}^2\right)+\gamma u_{\rm th}
 < \min(B_\psi-\psi, B_{\psi_{\rm p}}-\psi_{\rm p}).
\]

Here \(\sigma_{\rm sub}^2\) is the mass-weighted sum of the three peculiar
velocity variances inside a restricted cell. The centre must pass.
Count passing cells that connect to the centre through other passing
cells. They must account for at least half of the gas mass within two
mesh spacings for both cube sizes. Publish the measured fractions,
barrier heights, relative flow and centre offsets. These are instantaneous
diagnostics. Cooling, feedback, shocks and changing tides can alter them.

## Persistence and matching

Use consecutive scheduled science dumps of each model, with
\(a_2/a_1\leq1.30\). Never bridge a missing dump or use a partial
restart as an independent science epoch. Where the interval exceeds
this limit, persistence remains unmeasured. No new dump is requested
by this diagnostic. Advect each centre halfway across the conformal
time interval using its own peculiar bulk velocity. Match the predicted
positions within four level-12 cells, or 24.41 comoving kpc/h, using
periodic distances. Require one neighbour in each direction. At equal
expansion factors use the same tolerance without advection. A spatial
association need not identify the same matter.

The first eligible pair defines a candidate present at two sampled
times. Report the earlier time and the preceding valid nondetection
if there is one. The snapshots cannot establish continuous confinement
between samples. The same selection will apply to both resolutions
and to the [short-wave control](results/g451_long_wave_control_1918915/).
A signal must survive the resolution and aperture comparisons before
we interpret it. A gas concentration by itself supplies no rotation
curve or RAR.

## Timing of the gravity solve

The QUMOND checkpoint records the source generation. Require it to
match the hydro step and verify the gravity mode and schema. The
[old ΛCDM writer](results/g451_force_clock_pair_1900233/) can store
the previous force before solving for the current gas and particles.
Publish its candidates and positional matches as provisional. A
quantitative comparison needs a synchronized ΛCDM solve or a time
convergence measurement of the barriers. The [first
analysis](tools/g451_well_history.sbatch) uses the validated pairs at
redshifts 58.83 and 48.98 plus the QUMOND output at redshift 39. The
ΛCDM output that failed the thermal check at redshift 39 is excluded.
