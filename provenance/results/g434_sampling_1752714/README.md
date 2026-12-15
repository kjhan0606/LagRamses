# Stellar mass sampling and radial resolution in Group 434

Grammar job 1752714 read the startup namelist, the input mesh geometry
and the seven scored DDO 154 radii. Both manifests passed. This is a
calculation of bounds. No occupied cell sizes or star counts were measured.
DDO 154 sets a physical spacing example only.

## What changes with the level cap

For the 37.114 Mpc comoving box, the finest GRAFIC input stays at L12.
The stellar mass quantum is 0.1 times the mean L12 gas mass, or 459.7
solar masses. Multiple Poisson events in a cell can form one heavier
particle. At z=99 the overdensity criterion raises the threshold from
1 to 38.51 H atoms per cubic centimetre. The fixed physical criterion
takes over below z=28.61. The density must strictly exceed the threshold.
The temperature, leaf, level and passive mask checks must also pass.

| Cap | Width at z=0 (pc) | Minimum density for one quantum (H/cm³) | Nominal quanta per free-fall time at the threshold |
|---|---:|---:|---:|
| 17 | 283 | 0.00126 | 15.85 |
| 18 | 142 | 0.0101 | 1.98 |
| 19 | 70.8 | 0.0808 | 0.248 |
| 20 | 35.4 | 0.646 | 0.031 |
| 21 | 17.7 | 5.17 | 0.0039 |

Each row assumes the leaf reaches the cap. The last column is the
uncapped Poisson mean extrapolated to a free-fall time at fixed density
just above 1 H/cm³. It is not the number of accepted events. The 50%
depletion cap requires at least twice the stellar mass quantum per cell
for f_w=0. Thus L21 cells near the physical threshold cannot form stars.
Even L20 can be affected when the cap first opens at z=0.260, where the
mass requirement alone is 1.29 H/cm³. The gas-only refinement column
in bounds.tsv assumes an eligible marker and a score of eight initial
gas masses. Particle contributions and the time gate affect actual flags.

For the DDO 154 spacing of 0.588 kpc, a diagonal of an L17 cell already
fits within a ring interval. Test L17 and L18 first and record actual
leaf widths, radial-force convergence and stellar mass changes. Changing
the cap also changes when refinement becomes possible and the expected
number of stars sampled per cell. A matched static mass distribution is
needed to separate force errors from changes in the formation history.
No claim of converged bends follows from the geometric bound.

## Unit and source checks

Build 1752438 uses lagRamses/init_time.kjhan.f90 (GRAFIC mass_sph),
star_formation.kjhan.f90 (density, Poisson mean and depletion),
rho_fine.kjhan.f90 and flag_utils.kjhan.f90 (score and holdback).
The conversion uses cuRamses/units.f90 and cooling_module.f90 with
3.08e24 cm per Mpc, critical density 1.88e-29 h² g/cm³, X approximated
as 0.76, mH=1.66e-24 g and stellar_native_units.f90's solar mass.
The resulting nominal L12 CDM mass is 24775 solar masses. Keep this
unit convention distinct from the parent planning estimate of 24891
in job 1578517, which used the trace mass with critical density
2.77536627e11 h² solar masses per cubic Mpc. Compare code masses and
actual particle counts when testing membership.
