# Initial half-kick work evaluated without changing the trajectory

Grammar 1779954 used build 1779948 and runner dca9d996. All ten
original records on each of eight ranks matched the [control](../peak_eint_audit_1779825/)
exactly. Stage 2 uses a private copy after flux exchange. For h = g dt/2
it adds rho_old h to momentum and h · p_old + rho_old |h|²/2 to energy.
The fluxes still include the MUSCL gravity predictor. No floors or
pressure corrections enter the diagnostic.

| Update | Original negative count | Private copy negative count | Minimum in copy (code units) |
|---|---:|---:|---:|
| 0 | 73,232 | 0 | 1.28651e-13 |
| 1 | 534,095 | 157 | −9.28457e-14 |

Each update covers 256³ cells. The first result extends the
[accelerating contact](../peak_contact_1779938/) to a nonuniform
cosmological force. Update 1 starts from the original trajectory,
including its first cooling operation. The 157 cases cannot establish
the outcome of propagating the corrected state.

For a coupled test the old-state work must replace the kinetic energy
increment of the first kick, with the same momentum applied only once.
Keep the final synchronization and the predictor. Check the first
committed state against stage 2, then measure the next pre-cooling
minimum, summed work, mass, momentum and energy changes at matched
times. A successful two-step replay would still need time refinement
and separate AMR and QUMOND checks.
