# Heating in a smooth shear with zero gravitational acceleration

A translating shear heats numerically even with a conservative energy
update. The fractional change in thermal energy depends strongly on the
mesh and reconstruction. This measures one error mechanism in the
[early gas comparison](../paired_flux_1758542/README.md). It cannot
assign a numerical fraction to the heating in that cosmological run.

## Analytic control

In supercomoving units the inviscid periodic solution has constant
density, constant internal energy density and velocity
`(U,A cos(4π(x−U Δt)),A sin(4π(x−U Δt)))`. Its divergence vanishes and
the material velocity derivative is zero. The advecting velocity is
constant along x. There are no physical shocks in this solution.
Expansion at γ = 5/3 still changes the physical temperature. Quotes in
km/s use the initial conversion factor, including for the velocity errors.

The three initial (U, A) pairs in km/s are (40, 0), (0, 20) and (40, 20).
The [input generator](../../tools/paired_shear_ic.py) samples cell centres
on two levels. This defines discrete initial conditions, including the
transition between coarse and fine samples. A shared Λ-type background
sets the expansion. Only gas is carried on the grid. The fixed refinement
map requires the Poisson switch, with a zero analytic acceleration selected
in its place. No CDM particles, MOND forces, cooling, pressure fix, stars
or other sources enter. This fixture tests transport only.

## Measurements

Each column gives the percentage change of integrated internal energy
in code units, relative to the initial value, after 28 identical steps
from z = 49 to 47.96063. Uniform translation changes this ratio by less
than 10⁻¹² in every case.

| Method | Stationary 16³ | Stationary 32³ | Advected 16³ | Advected 32³ |
|---|---:|---:|---:|---:|
| Minmod LLF | 0.25957 | 0.05422 | 14.878 | 3.180 |
| Minmod HLLC | 0.00520 | 0.00038 | 14.612 | 3.125 |
| Sonic limiter LLF | 0.62403 | 0.30282 | 36.082 | 17.819 |
| Constant LLF | 0.65254 | 0.33188 | 37.691 | 19.580 |

With HLLC, advection converts 0.0309% and 0.00661% of the initial
transverse kinetic energy into internal energy on the two meshes.
The change is large relative to the small thermal reservoir. In the
same cases the mass-weighted mean log entropy proxy ln(u/ρ^(5/3))
increases by 0.13575 and 0.03071. Fractional total energy drift is below
4 × 10⁻¹³ in all 24 cases. Global energy conservation therefore leaves a
substantial uncertainty in temperature.

On the finer mesh, [HLLC regional ratios](analysis/regions.csv) for
stationary shear show local exchanges. Coarse cells touching a fine face
lose 0.09835% of their initial thermal energy while the fine patch gains
0.09818%. All other coarse cells together change by less than 10⁻⁸ in
relative terms. In the advected case these other coarse cells gain 3.168%
and occupy 97.27% of the volume. The excess extends beyond the faces.
Regional changes include transport across zone edges. They do not locate
the dissipation sites. Two spacings alone give no asymptotic error bound.

## Provenance and decision

Build 1758578 stopped before compilation on an ambiguous patch location.
Grammar 1758589 at 227cf7da pinned the [diagnostic](build/shear.patch) to
the primary force call. Stage 1758590 at that revision and array 1758618
at 754231f2 used 24 fresh directories. No snapshots or backups were written.
Job 1758642 at 3ac8354c passed [37 tests](analysis/tests.log). The
[audit](../../tools/paired_shear_audit.py) verified all 58 zero-force
markers per run, both refinement maps, inventories, initial momentum,
positive thermal states and matched clocks. Raw endpoint and time-series
files remain on GPFS in /gpfs/kjhan/RAR_QUMOND/runs/paired_shear_1758590.
Their hashes accompany the compressed logs.

[Summary](analysis/heating.csv) · [Detailed audit](analysis/audit.json)

Keep the production defaults unchanged. For Paper II test the actual
cosmological gas at matched phases and resolution, measuring the
thermal and force errors separately. The control supplies neither a
temperature correction for those data nor evidence for a gravity law.
