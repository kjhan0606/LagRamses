# Do local gas concentrations in G451 contract below the cosmic mean?

The [early search](../g451_well_clock_1919072/measured/) found no
QUMOND cells above the cosmic mean in the original zoom at three
epochs. This prevented any test of local confinement. A gas peak can
still contract in a region that is less dense than average. We will
measure the proper expansion of the gas around every strict local
maximum and report the effect of the density cut separately.

## Sample and physical units

We apply [one selection](../../tools/g451_local_gas.py) to the two
cosmologies at each output. We average the gas density and momentum
over each level-12 cell by volume. A cell spans 25/4096 comoving Mpc/h.
We smooth the density over three cells along each axis. A peak must
exceed all 728 other values within the surrounding cube of nine
cells per side. All 11³ cells that contribute to this comparison must
be fully covered. The search centres lie in the original 2,015 parent
cells. Neighbours may extend outside the selected region.

For each model, the peaks above the cosmic mean must reproduce the
[registered density selection](../../tools/g451_gas_wells.py).
The QUMOND check at redshift 39 also requires the original 8,248,389
searchable cells and zero smoothed cells above the mean. Comparisons
between models use only centres that both runs resolve at the same
epoch. The mask can change with time. The number of searchable cells
and all peaks within each individual mask are also recorded.

## Proper radial motion

In spheres of radius two and four grid intervals we subtract the
mass weighted mean peculiar velocity and add the local Hubble flow.
The slope of proper radial velocity with proper radius, in units of
the Hubble rate, is

$$
D = \frac{\sum_i m_i\,\boldsymbol r_i\cdot
(\boldsymbol v_i-\bar{\boldsymbol v}+H\boldsymbol r_i)}
{H\sum_i m_i |\boldsymbol r_i|^2}.
$$

Pure Hubble flow gives $D=1$. A value between zero and one means slower
expansion. We count peaks with $D<0$ in both spheres and give the
counts for each radius. This measures instantaneous contraction.
It cannot establish that the gas remains bound, forms a galaxy or
supports a rotating disc. Nearby apertures overlap. Small differences
between a peak and its nearest competitor can also reflect numerical
noise. The compressed table reports these gaps and both rates.

## Execution

The [redshift 39 job](submit-39.txt) reads outputs 1913267 and 1910324.
The [redshift 29 job](submit-29.txt) requires the successful completion
of that check and both writers, 1913546 and 1923828. The actual job
IDs are 1924435 and 1924440. The other IDs in the receipts are
scheduler forecasts from test submissions. Each job requests one CPU,
14 GiB and 15 minutes. Neither job writes a simulation snapshot.
At [registration](queue.psv) both analyses were pending at priority 1.
Production and the stellar and rotation analyses have no dependency on
these measurements. The [15 tests](tests.log) use synthetic fields.
