# Radial momentum across AMR faces in the matched gas calculation

The [earlier test](rar_annuli_2026-12-21.md) found a large discrepancy
between the gas momentum equation evaluated at cell centres and the
actual radial force. We reproduced that discrepancy in the same code
and recovered the applied gravity impulse from the Riemann fluxes and
the change in gas momentum. Each gravity law passed separately.
The agreement tests the discrete momentum update. It does not establish
that the computed force has converged to the physical force of a galaxy.

## Momentum at a common set of positions

Use the same translating frame as the earlier test. Define the vector
B at each cell centre as the product of the compact spatial window and
the in-plane displacement from the moving centre. Fix B to the end of
the transport step, immediately before the grid changes. Use the same
B for both kicks and both measurements of momentum. Define p as the
momentum density relative to the frame, V as the leaf volume and u as
the constant frame velocity. For the old and new states i = 0, 1, write

    Jᵢ = Σ V B · pᵢ
    Gᵢ = −Σ V ρᵢ B · gᵢ
    F  = Σ V B · (δp_lab − u δρ).

Here δp_lab and δρ are signed contributions from the hydrodynamic
fluxes alone. They already include the timestep and inverse cell width.
At a coarse–fine face, the fine cell contributes its own change, and
the coarse cell receives the opposite impulse with its own B. We use
the fine volume for both contributions. At fixed dimensionality this
is equivalent to multiplying by 1/8 in the coarse update in three
dimensions. We include only leaf contributions and apply the same mask
as the CPU Godunov solver. The [face calculation](tools/rar_face_capture.inc)
samples the Riemann fluxes before the conservative update.
The [accumulator](tools/rar_face_moment.inc) uses one thread per MPI rank.

For M equal to the mean of the two endpoint window masses as in the
previous test, the identity is

    (J₀ + F − J₁) / (M Δt) = (G₀ + G₁) / (2 M).

The left side uses no columns from the gravity solver. The simulation
itself includes gravity in the prediction of the interface states.
This identity checks momentum accounting within a simulation. A single
velocity map cannot provide the two momenta or the fluxes.

The earlier continuum estimate used a different window at each epoch.
We keep those columns to reproduce its residual. To express the new
identity in terms of the earlier measurements, add the shift of the
initial momentum to the end window and change the weighting of the
initial force as well. The latter correction alone matters at the
percent level. Both constructions stop before regridding or stellar
mass exchange. The separate measurements at these two stages remain
available in the compact tables.

## Checks against the cell exports

[Grammar 1798287](results/rar_face_moment_build_1798287/) built the private
CPU executable. The two fixed-epoch checks passed. [Job 1798292](results/rar_face_moment_pair_1798292/)
used the same initial conditions, solver and output schedule as
1798232. Both models reproduced all 192 records of the earlier
window measurements exactly. This run disabled the per-cell exports.

[Job 1798322](results/rar_face_moment_check_1798322/report.json) compared
the compact calculation to 1798232. Before gravity was applied,
the archived radial momentum agreed with J₀ + F to 2.44 × 10⁻¹⁹ or
better in code units for both models. In each of the six windows at
each of eight steps, the reconstructed impulse had the same sign as
the applied force. The [table](results/rar_face_moment_check_1798322/budget.csv)
also gives the separate terms. Earlier verification jobs 1798307
and 1798318 stopped because the test compared a zero-based index
against a count. The corrected analysis checked index 23 against
24 files per rank and used the same simulation data.

| Relative rms error | Newtonian gas | QUMOND | QUMOND minus Newtonian |
|---|---:|---:|---:|
| All terms | 6.56 × 10⁻¹¹ | 1.52 × 10⁻¹¹ | 2.68 × 10⁻¹¹ |
| Omit coarse receivers | 1304 | 284 | 0.00826 |
| Omit frame velocity times mass flux | 289 | 62.8 | 0.115 |
| Omit the shift of the initial momentum | 458 | 99.6 | 0.105 |
| Use the earlier force weights | 0.00930 | 0.01196 | 0.01270 |

Each entry divides the rms error by the rms direct force in squared
code speed for that column. The last four rows deliberately omit one
term at a time during analysis. They illustrate how large common
errors can cancel between the runs. The earlier continuum estimate
included no numerical face data. Its large discrepancy reflects the
difference between a continuum quadrature and the numerical update
on this mesh. The test cannot apportion that discrepancy among
diffusion, interpolation, time centering and spatial sampling.

## Changing the Riemann solver

We repeated both simulations in [1798331](results/rar_annuli_hllc_1798331/)
with HLLC, as used in the Group 434 diagnostic. The only change to
each namelist was the solver. [Analysis 1798338](results/rar_annuli_response_1798338/response.json)
verified the input change and the matching initial measurements.
It uses only the compact output, without the old per-cell exports.
The [radial table](results/rar_annuli_response_1798338/solver.csv)
contains each run and the signed difference between the gravity laws.

| Quantity | Local Lax–Friedrichs | HLLC |
|---|---:|---:|
| Balance error relative to Newtonian gravity | 6.56 × 10⁻¹¹ | 6.94 × 10⁻¹¹ |
| Balance error relative to QUMOND gravity | 1.52 × 10⁻¹¹ | 1.46 × 10⁻¹¹ |
| Balance error relative to the force difference | 2.68 × 10⁻¹¹ | 2.76 × 10⁻¹¹ |
| Continuum error relative to the force difference, moving windows | 0.245% | 0.240% |

Changing the solver changed the paired force difference by **0.00253%**
in rms relative to the local Lax–Friedrichs difference. This ratio
increased from 0.00031% at the first step to 0.00356% at the eighth.
No sign changed. The gas had little time to diverge. All measured
forces point outwards relative to the prescribed origin. As before,
these are baryonic test boxes at z = 49. Neither contains a CDM halo
or a settled disc. The result cannot determine an observational RAR
or establish numerical convergence of a long cosmological run.

## Reproduction and scope

The [build](tools/rar_face_moment_build.sbatch) adds the recording code
to a private copy of the runtime and CPU flux routines, leaving the
production binary unchanged. Each run uses four MPI ranks on Grammar,
one thread per rank and 4 GiB per rank. The namelists are stored as
`{qumond,newton}/effective.nml` under each of the following roots.

- `/gpfs/kjhan/RAR_QUMOND/runs/rar_face_moment_pair_lDpefoSr`
- `/gpfs/kjhan/RAR_QUMOND/runs/rar_annuli_hllc_L0BtbO2L`

Both pairs ran eight steps. They used the same z = 49 gas, cooling,
UV heating, metals and stellar prescriptions as the earlier calculation.
There were no sinks, AGN, dust or radiation transport. The future output
at a = 1.1 and t = 10¹⁰⁰ with noutput = 1 and both periodic intervals
set to 10⁹ produced no dumps or backups. Neither run wrote per-cell
force, kick or remap tables. The two compact tables occupy 94,992 bytes
per model. With the executable and existing stellar logs each pair used
117 MiB. The first estimate of 100 MiB was low.

For each step and ring, RAR_FACE_MOMENT_V1 gives step, ring, final
code time, Δt, J₀, G₀ and the four contributions to F. These are
momentum and the frame correction due to mass flux at the native
level, then the corresponding two contributions at coarse receivers.
The companion RAR_ANNULUS_V1 record at stage 1 supplies J₁ and G₁.
A post-processing calculation can use these columns to test transport
away from an assumed steady state. Applying this to a real zoom
requires a specified centre and velocity history and explicit handling
of momentum sources during the interval. A conservation check should
accompany measurements of the radial field at more than one resolution.
