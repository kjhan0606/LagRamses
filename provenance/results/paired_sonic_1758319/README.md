# Velocity slope limiting keeps the test positive but alters the cold gas

**Decision. Keep slope type 9 experimental.** The [earlier negative cell](../lcdm_thermal_1757995/README.md)
stays positive through the longer runs. The limiter acts on nearly all
ΛCDM reconstructions and bears on the measured density growth. These
checks do not qualify a long simulation or establish a physical difference
between the cosmologies.

## Design

We used the [same restricted initial fields](../qumond_parent_spectra_1757442/README.md),
fixed 16³/32³ mesh, adiabatic ideal gas and LLF solver as the
[previous growth trials](../paired_growth_1757873/README.md).
No pressure fix, cooling, stars, AGN, metal enrichment, dust or
radiative transfer entered. The ΛCDM trial contains live CDM.
The two other trials share the baryon-only GR seed and Λ background.
Newtonian gas alone isolates the effect of changing the gravitational
operator. The backgrounds advance through unequal proper times.

At c93b6519 the opt-in limiter rescales the three minmod velocity slopes
together when their Frobenius norm exceeds the sound speed. The pressure,
density and scalar slopes retain their original values. Adding a uniform
velocity does not change the criterion. The [unit test](../../../tests/test_sonic_slope.f90)
checks the reconstruction. Nothing here proves positivity in general.
The thermal design review by Astra recommended a common algorithm across
branches, counts of how often it acts, checks of conservation and entropy,
and comparison at fixed wavelengths under grid refinement. The last
check remains open.

## Results

Growth below is the increase in the RMS gas density contrast relative to
each branch's own initial RMS at z = 49. It uses the signed modes with
0 < |j| ≤ 7 after volume averaging to 16³. U denotes volume-integrated
internal energy in code units. The columns use matched expansion factors.
Only the six limited cases reach z = 47. The shorter step in each pair
halves the expansion cap for ΛCDM or the fixed code step for gas only.

| Case | Limited sites (%) | Growth to 48 (%) | U(48)/U(start) | Growth to 47 (%) | U(47)/U(start) |
|---|---:|---:|---:|---:|---:|
| ΛCDM minmod | off | 2.09473 | 1.55840 | — | — |
| ΛCDM piecewise constant, short step | off | 1.80908 | 2.24159 | — | — |
| ΛCDM limited | 99.8593 | 1.84980 | 2.21543 | 3.77436 | 3.55380 |
| ΛCDM limited, short step | 99.8591 | 1.84982 | 2.21566 | 3.77437 | 3.55428 |
| Newtonian gas | 0 | 2.03062 | 1.00000 | 4.14592 | 1.00000 |
| Newtonian gas, short step | 0 | 2.03063 | 1.00000 | 4.14591 | 1.00000 |
| QUMOND | 0 | 3.48146 | 1.00000 | 10.14078 | 1.00000 |
| QUMOND, short step | 0 | 3.48148 | 1.00000 | 10.14055 | 1.00000 |

Counts refer to the eight central sites of each reconstructed grid,
including covered sites, over 4,608 visits per step. There are 4,544
leaves. The two controls reproduce the earlier gas records byte for byte.
The four baryon-only records reproduce their corresponding shorter
minmod prefixes exactly. At z = 48 the change in the ΛCDM contrast vector
upon switching from minmod to the limiter has norm 17.55% of the limited
increment from the seed. Halving the time step with the limiter changes
the vector by 0.0035% of the short-step increment. All values use the full
band. The contrast RMS ratio of QUMOND to ΛCDM gas is still just 0.6953%
at z = 47. The elapsed times to that redshift are 7.784 and 3.080 Myr
respectively. Different initial amplitudes and expansion histories limit
physical interpretation.

The [budget](../../tools/paired_sonic.patch) sums disjoint leaf volumes
before and after fluxes. Across the eight histories, the largest absolute
relative errors per transport step are below 8 × 10⁻¹⁵ for gas mass and
total gas energy and 4 × 10⁻¹⁶ for momentum normalized by the volume
integral of the momentum L1 norm. The separate gravity terms can do work.
The volume-integrated thermal change in any nontransport interval stays
below 3.3 × 10⁻¹⁴ of the initial thermal energy.

At the last stored step, slightly past z = 47, the volume-weighted median
ratio of final to initial K = u / ρ^(5/3) is 3.004 in the short-step
limited ΛCDM trial, with u the internal energy density. The 99th
percentile is 13.91. This compares fixed cells and cannot identify the
entropy history of an individual fluid element. The strong change, its
sensitivity to reconstruction and the wide activation of the limiter
warrant testing dissipation against an independent smooth-flow reference
and a finer grid using the same input modes. Global conservation and
positive thermal energy alone are insufficient.

## Reproduction

- Grammar [1758169](build/COMPLETE) compiled the isolated binary and ran
  the slope and gravity tests. [1758249](simulation/status.txt) at 7fa92d3f
  completed eight trajectories in 86 s. No dumps or backups were created.
- The analysis in [1758274](rejected/1758274/tests.log) stopped in a
  unit test because level summation retained extrema. The corrected
  analysis [1758291](rejected/1758291/sonic_audit_1758291.err) requested
  z = 47 outside the flat control's time span. The final analysis limits
  both controls to z ≥ 48. No inputs or simulations changed.
- Grammar [1758319](analysis/COMPLETE) at 866a8854 passed [30 tests](analysis/tests.log)
  and checked inventories, clocks, solvers, leaf coverage, thermal signs,
  counts, fluxes and controls. [Audit](analysis/audit.json) ·
  [Growth](analysis/growth.csv) · [Differences](analysis/differences.csv) ·
  [History](analysis/history.csv) · [Checksums](archive.sha256).

Original files remain under `/gpfs/kjhan/RAR_QUMOND` in
`builds/paired_sonic_1758169`, `runs/paired_sonic_from_1757995`
and `analysis/sonic_audit_1758319`. The run manifest refers to
uncompressed logs and original binary files.
