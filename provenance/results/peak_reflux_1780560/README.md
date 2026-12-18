# Conservative gas flux at a 2:1 level boundary

Grammar 1780560 tested the isolated Fortran candidate from c228f699.
It did not modify the evolution solver. Inputs included constant gas,
a cold coarse cell facing a hotter neighbour, a passive-density jump,
and states and fluxes from [1780226](../peak_eint_replay_1780226/)
reassigned to synthetic interfaces. The last group is a stress test.
The original records came from a uniform grid.

## Geometry and time steps

Let the coarse cell have width H and step T. The fine cell has width
H/2. For each fine step of duration t, let w=t/T. On each of four
subfaces the fine code stores the numerical flux F multiplied by 2t/H.
The coarse cell receives the opposite contribution divided by eight.
This gives the area and time weight w/4 multiplying (T/H) F. Across the
four subfaces and steps these weights sum to one when the steps cover T.

The candidate tests both actual receiving states after their respective
initial half kicks. It scales the directional test by the larger of
T/H and 2t/H. For the smaller factor the directional state lies on the
line segment between the starting state and the tested state. The
coarse directional state is the weighted average over the subfaces and
substeps. This argument needs an unchanged coarse starting state and
coarse physical flux over T, admissible inputs, one consistent normal,
a common accepted flux on both sides, a valid local wave-speed bound,
and complete time coverage. It does not validate source updates,
interpolation, boundaries in motion, asynchronous gravity, or rounding
in an actual mesh hierarchy.

## Results

Each group exercised either one fine step, two equal steps or two
unequal steps with weights 1/4 and 3/4. The states were frozen. The
code tested 1,200 subface contributions across 180 groups. It left
constant gas unchanged. Before limiting, 18 cold, 18 passive and 24
reassigned groups violated the energy or passive-density condition.
The limited directional tests passed on both sides. The worst relative
imbalance across 18 conserved fields was 4.21e-16 or less.

Job 1780550 did not locate the Intel runtime. Job 1780555 exposed an
ill-conditioned relative comparison against zero momentum at rest.
The final check bounds the difference between two forms of the same
update by 32 machine epsilons times the componentwise sum of absolute
contributions. Energy must still be strictly positive and passive
densities nonnegative. The separate conservation test is unchanged.

The local copy omits the two generated text tables. Their hashes remain
in artifacts.sha256. Check local files with sha256sum --ignore-missing
-c artifacts.sha256. The full records remain in
/gpfs/kjhan/RAR_QUMOND/analysis/peak_reflux_1780560/.
