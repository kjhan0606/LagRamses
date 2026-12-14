# Paired gravity and cooling test at redshift 49

[Grammar job 1747147](slurm_accounting.txt) ran revision
[1c16c4d](revision.txt) in 198 seconds including compilation. All four
integrations passed. The periodic baryon-only box used 1,016 fixed leaves
at levels 3 to 5, one CPU and the same perturbation for both gravity
laws. The nominal and half steps were 0.02 and 0.01 in supercomoving
units. The [four effective namelists](effective_namelist_paths.txt) used
inaccessible output times and produced no full dumps or backups.
Raw tables and logs remain in
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_cosmo_step_1747147`.
Both input and result hashes were checked on Grammar. The copied
namelists and [summary](summary.json) also match those manifests.

Each run advanced by 0.232741 Myr of proper time. The largest individual
interval discrepancy relative to independent Friedmann integration was
0.09014 per cent. The maximum relative gas mass drift was 1.11e-15.
All 12,192 thermal updates cooled the gas. No net heating was sampled.
The age conversion used the stellar module but the box contained only
gas. This checks the clock convention without testing stellar returns.

For each step size define D as the final QUMOND field minus the Newtonian
baryon field at the same scale factor. We report the volume-weighted L2
norm of the change in D divided by the finer norm of D. The cosine tests
whether the two signed difference fields point in the same direction.

| Field | Relative change in D | Cosine |
| --- | ---: | ---: |
| Acceleration | 1.003e-6 | >0.999999 |
| Peculiar velocity | 1.279e-6 | >0.999999 |
| Gas density | 0.006911 | 0.999976 |
| Internal energy density | 0.104734 | 0.999691 |

The [earlier three cases](../qumond_cosmo_cooling_1607453/README.md)
could only compare the QUMOND timestep shift to the force-law gap.
The fourth case shows that much of the density and energy change with
step size is common to both calculations. Internal energy remains the
most timestep-sensitive difference. Two step sizes do not establish
convergence order, and differences can cancel shared errors. This test
does not measure a galaxy RAR or compare with a dark matter halo.

## Cancellation already required by the two archived step sizes

Let X be the change in the final internal energy density gap D when
halving the timestep. Let C be the corresponding change in the gap
between accumulated accepted cooling increments. Both use QUMOND
minus Newtonian and half step minus full step, in code units. Define
R = X − C. R includes transport, the first recorded state, gravity
kicks and any remaining bookkeeping differences.

The [archived report](summary.json) gives the integral I of C on each
fixed AMR level from the signed sum of the accepted energy records.

| Level | Volume V | I in code units |
| --- | ---: | ---: |
| 3 | 0.875 | +3.17058e−16 |
| 4 | 0.123046875 | −3.69616e−16 |
| 5 | 0.001953125 | −1.16798e−17 |

Each level occupies disjoint leaf volume. Cauchy–Schwarz gives
‖C‖ ≥ B = sqrt(sum of I²/V) = 1.13799e−15 in the volume norm.
The measured ‖X‖ is 5.46237e−16. Thus ‖C‖/‖X‖ ≥ 2.0833 and
‖R‖ ≥ B − ‖X‖ ≈ 5.91748e−16. Using the total gas energy changes
across the same cooling calls gives 2.08332 for the first bound,
versus 2.08332 from the accepted increments at six significant digits.
Both measurements come from the same runs.

Since B exceeds ‖X‖, R must have a negative component along C.
The component of C perpendicular to R equals the component of X
perpendicular to R and has norm at most ‖X‖. The cosine between C
and R is therefore at most −sqrt(1 − (‖X‖/B)²), about −0.8773.
The measured 10.47 per cent change in the signed gap includes
substantial cancellation. No individual transport contribution or
physical convergence order follows from the bound. The result uses
the recorded floating-point values and assumes the same fixed mesh
in all four cases. The [regression](../../../tests/test_qumond_three_steps.py)
checks the archived summary digest and both bounds. The three-step
analysis also compares the level integrals against the cell ledger.

## Third timestep and internal energy accounting

The [follow-up runner](../../tools/qumond_cosmo_quarter.sbatch) verifies
the executable, IC and raw results of 1747147 against this archive. Only
the two new eight-step cases run at dt=0.005. The [analysis](../../../tests/check_qumond_three_steps.py)
reconstructs the previous four cases, requires the original paired
metrics to agree, and compares all six endpoints at common proper time.
For each model and the signed difference the apparent order is log₂ of
the ratio of successive change norms. Inspect the cosine between the
two changes as well. Shrinking norms with rotating or reversing errors
do not establish a leading error term of fixed shape.

The first recorded internal energy is after the first transport update
and before the first gravity kick. Retain it separately for each run.
Then accumulate the changes between steps, the accepted cooling source,
both kick increments and the residual between kicks after subtracting
cooling. The terms telescope cell by cell in code units. For a difference
field D and term X, the signed share is the volume-weighted inner product
of X with D divided by the squared norm of D. Cancellation can yield
negative shares or shares above one. Check the reconstruction residual
relative to D before interpreting any share. This accounting tracks
where changes appear in the split update. It cannot isolate the causal
effect of cooling on later transport.

### Stellar birth chemistry for a subsequent test

Job 1747147 contained no stars. For the separate z=49 stellar test,
the existing birth ledger now records the stellar metallicity, the
donor metallicity and the eleven primitive donor element fractions
before the gas returns to conservative variables. This diagnostic applies
to channel-resolved enrichment with Z in slot 6 and elements in 7–17.
The element count comes from the compiled stellar contract. The legacy
yield-table count can remain zero for this configuration.

The [audit](../../../tests/check_qumond_cosmo_stellar.py) joins these
records to accepted births by step, level, cell and identity for a
single rank. For each step it compares the gas debit in each scalar
with the sum of accepted birth mass times donor fraction. It also
checks that each particle inherited the donor Z. The individual
element fractions characterize the donor gas. This does not establish
that the particle stores an individual abundance vector. Keep the
total metal field separate from the tracked elements when summing mass.

The report records changes between the end of each birth update and
the next pre-return inventory separately. Such changes require a
transport audit and cannot be assigned to stellar production from
these records alone. The [fabricated transaction tests](../../../tests/test_cosmo_stellar.py)
exercise mismatched compositions and nonconservative scalar changes.
A compiled cosmological run with this diagnostic is still required.

### Fixed-mesh composition transport and executable identity

The stellar checker now also compares the last post-birth inventory
of each interval with the next pre-return inventory. For periodic gas
without sinks the global mass in each advected slot should be unchanged
during this part of the step. Apply the existing absolute inventory
tolerance of 2e-13 code mass to each difference. This diagnostic threshold
needs verification with compiled output. It cannot detect spatial
redistribution within a species at fixed total mass.

From the first pre-return inventory through the final birth, compare
the net gas change with the integrated accepted stellar returns minus
the material taken into stars. Slots 6 through 17 contain total metals
and eleven individual elements. Keep all twelve balances separate.
The reported cumulative allowance adds the absolute inventory tolerances
for the three joins per step and the intervening transport intervals,
plus relative allowances on returned and removed mass. Flag each return
that exceeds the allowance. A passing balance alone cannot resolve
a smaller yield. A synthetic H-to-He transfer passes local source tests
but fails the new transport comparison.

The newer AMR parameters differ from the 1602168 hydro kernel interface.
For those revisions use the stellar runner with arguments
`REV --stellar FULL_BUILD_JOB_ID EXECUTABLE_SHA256` after a verified
[clean CPU build](../../../tests/bimond/build_rational.sbatch). The
[helper](../../tools/rar_uniform_cpu_build.sh) checks the recorded source,
compiler, modules, build options and binary hash before using that
executable. The stellar namelists select Newtonian baryons or QUMOND.
The compiled BIMOND option stays inactive. The z=49 exercise excludes
AGN. The separate [seeded BH test](../../rar_native_sink_endpoint_2026-11-08.md)
covers nonexpanding gas only.

## Separating the imposed external field from the gravity contrast

The original QUMOND calculation used a constant physical Newtonian
external acceleration of 6e-9 cm/s² along positive y, half of a0.
The Newtonian branch explicitly zeroes the external vector. The QUMOND
solver adds the vector to minus the Newtonian potential gradient before
forming the phantom flux. The uniform field is not a separate gas kick.
The two-step comparison above therefore measures a conditional response.

Pass REV --zero-field to qumond_cosmo_quarter.sbatch to run the two
eight-step controls and three zero-field QUMOND calculations at 2, 4
and 8 steps. Only the external vector changes for a given QUMOND step
size. Reuse the four archived runs and check the coefficients at every
epoch. The output records separate signed contrasts Q(0) minus N and
Q(0.5 a0) minus Q(0), plus the reconstruction of Q(0.5 a0) minus N.
The second contrast includes the hydrodynamic response over the full
integration. It does not measure the instantaneous change at fixed final
density. Compare the change norms and direction across time steps for
both contrasts. A large signed projection can reflect cancellation.

The five new runs use the same archived CPU executable and fixed mesh.
Effective namelists live in /gpfs/kjhan/RAR_QUMOND/runs/qumond_cosmo_quarter_JOBID/
under newtonian_quarter, qumond_quarter, qumond_zero, qumond_zero_half
and qumond_zero_quarter. Only diagnostic tables and logs are expected.
Neither a cosmological transfer realization nor a CDM halo enters the test.
