# Entropy across a fixed refinement interface

The Lambda CDM control can lose entropy locally even if the integral of
internal energy hardly changes. The reference treatment transfers total
energy and momentum between levels. Transferring internal energy and
momentum removes all below-minimum values on the coarse side of the
interface at the final step for beta = 1 on the three grids tested.
One base cell away from the interface still falls below the initial
minimum on each grid. Keep production settings unchanged.

## Experiment

All measurements use the periodic 25 comoving Mpc/h box with the same
initial modes through index 7, starting at z = 49. Live CDM and an ideal
gas with gamma = 5/3 evolve for 60 synchronous steps. The central quarter
along each axis has twice the base resolution. The initial thermodynamic
state is taken as uniform within each leaf. No cooling, heating, stellar
or AGN feedback, metals, dust or radiation transport enters. See the
[original controls](../paired_dual64_1760123) for the energy replacement
criterion. The effective namelists differ from the corresponding controls
only in interpol_var and, for preflights, the stopping step.

- Mode 0 uses density, momentum and total energy.
- Mode 1 uses density, momentum and internal energy.
- Mode 2 uses density, velocity and internal energy with a momentum correction.

The selector changes both prolongation and restriction. The experiment
does not isolate an individual operation or prove that the scheme conserves
total energy in a changing mesh. Both new modes were run with beta = 0
and 1 on the 64 mesh. Mode 1 with beta = 1 was also run on 16 and 32.
All six new cases passed a two-step test before the 60-step evolution.
The checks compare the initial gas, force fields and step clocks within
each pair, verify particle inventories and the gas energy budget, and
reject nonconverged gravity, nonpositive committed thermal states and
unexpected dumps. No snapshot or backup was written.

## Measurements

At step 60 (z = 46.799336) let K = u/rho^(5/3) for internal energy
density u. A face neighbour shares a face with the refined region on
the coarse side. Count each disjoint leaf once. Fractions below the
initial global minimum refer to the total gas mass on both levels.

| Base cells per side | Mode | All cells below | Face neighbours below | Mass below (%) | Final minimum / initial minimum |
|---|---|---|---|---|---|
| 16 | 0 | 21 | 20 | 0.530 | 0.68648 |
| 16 | 1 | 1 | 0 | 0.0286 | 0.99924 |
| 32 | 0 | 68 | 67 | 0.211 | 0.49850 |
| 32 | 1 | 1 | 0 | 0.00366 | 0.99902 |
| 64 | 0 | 168 | 167 | 0.0650 | 0.23468 |
| 64 | 1 | 1 | 0 | 0.000459 | 0.99979 |

All rows use beta = 1. On the 64 mesh at beta = 0, the count of
face neighbours below the bound falls from 124 to 7. The total count
falls from 274 to 157. The mean log K still increases by 0.08403 for
mode 1. At beta = 1, mode 1 the change in the mean log K is
−1.96e-6 and the replacement still removes 9.24 per cent of the initial
thermal energy by step 60. The latest result therefore does not validate
thermal evolution through shocks, radiative cooling or galaxy formation.
The hottest and coldest values can respond differently to a mesh change.

For the 64 mesh at beta = 1, changing from mode 0 to 1 moves the density
growth vector by 2.39e-6 of the mode 0 norm at z = 47. Mode 2 gives
2.65e-4. The relative distance between the 32 and 64 growth vectors for
mode 1 is 0.02869. Growth uses 1,418 signed modes on a common 16 cubed
mesh and linear interpolation in scale factor at steps 54 and 55.
The entropy comparisons use the final step, without time interpolation.

## Entropy test

For an adiabatic parcel K remains constant in smooth flow and increases
in an admissible shock. Define X = K^(1/gamma) normalized by the initial
mass-weighted mean of K^(1/gamma). For every nonnegative cap t the
mass integral of min(X,t) cannot decrease. In conservative variables,
internal energy density is the concave function E − |p|²/(2 rho).
The cell contribution per volume is the minimum of a constant times
u^(1/gamma) and t rho. Concavity preserves the lower bound under
conservative averaging even for a mixture of different velocities.
The test assumes the stored initial leaf state represents a uniform
cell. Unresolved initial structure or radiative losses would change
the test. The diagnostic measures numerical error for the prescribed
cell states. A pass would be necessary and insufficient for accuracy.

The cap loss is the maximum drop in the normalized mean over the
union of both sets of knots and zero. Between knots the difference is
linear. An independent calculation gives the same maximum from the
integrated lower quantiles over all mass fractions. For sorted X and
cumulative mass fraction p, the capped mean is the minimum over p of
the integrated lower quantile plus (1 − p)t. The reverse transform
maximizes the capped mean minus (1 − p)t. Both representations give
the same one-sided uniform difference. The cap loss is not a mass
fraction. The direct count uses a relative tolerance of 1e-10 in X.
The log K calculation uses the equivalent threshold and identifies
face neighbours independently of the full one-cell layer.

## Provenance and reproduction

Run `bash rebuild.sh trial` from the archive root with a fresh output
directory on a compute node. NumPy and Python suffice. The tested versions
are in paired_interp_replay_1761353/versions.txt. The three CSV files
contain fractions unless a heading explicitly indicates a count. The
steps start with the saved leaf states, energy integrals and bracketed
density records. They do not run lagRamses. Original run manifests
refer to the uncompressed files on the cluster. Use archive.sha256 to
verify the portable archive.

Grammar job 1761269 stopped when the first aggregation check added a
cell count to the regional mass sum. Commit 975ad066 restricted the sum
to the four regional masses. Job 1761275 verified all six original cases.
Array 1761302 used e8552f1b and the precision diagnostic executable built
from af63316e with the archived diagnostics. Job 1761325 at adf3d07d
replayed the six 64 mesh cases. Array 1761349 at 9c9ee995 used the
original smaller mesh executables. Job 1761353 at ebed1a82 reproduced
the entropy and 64 mesh tables before checking the comparison across
resolutions. No third-party galaxy velocities entered the analysis.
