# Adiabatic gas in an expanding baryon-only box

Grammar job 1607264 finished in 10 seconds on one CPU. The three runs evolved the same prescribed GRAFIC gas perturbation in a periodic box of 16 comoving Mpc from redshift 49 to 48.9371. The flat background had Ωm = Ωb = 0.0493017 and H0 = 67.36 km/s/Mpc. Newtonian baryon gravity provided the solver control. The QUMOND cases used a physical external acceleration of 0.5 a0 in the y direction. The fixed hierarchy contained 448, 504 and 64 leaf cells at levels 3, 4 and 5, respectively. Stellar and AGN sources, cooling, heating, dust and radiation transport were off. [Run inputs](qumond/effective.nml) · [Measured results](summary.json) · [Accounting](slurm_accounting.txt)

| Measurement | Result |
| --- | ---: |
| Maximum relative change in total gas mass across the three runs | 8.88 × 10⁻¹⁶ |
| Fractional difference between elapsed supercomoving time and the Friedmann integral | 0.00201 |
| QUMOND endpoint density difference on halving the step, relative to the density change over the run | 5.27 × 10⁻⁵ |
| Newtonian–QUMOND difference in endpoint x acceleration relative to the QUMOND x acceleration | 0.4989 |
| Newtonian–QUMOND difference in endpoint gas density relative to the QUMOND gas density | 9.71 × 10⁻⁸ |

The QUMOND runs took two steps of 0.02 and four steps of 0.01 in supercomoving time. Both reached a = 0.0200251967. The field comparisons use volume-weighted L2 norms over the same 1,016 leaves. Each half-kick used the source density and the field published at the corresponding end of the step. The run saved zero full snapshots. The brief interval tests the timing of the gravity terms. A galaxy formation calculation still requires evolving refinement, parallel gravity and coupled source physics. [Verifier](../../../tests/check_qumond_cosmo_step.py) · [Execution log](qumond/run.log)

## Internal energy during gravity half-kicks

The archived kick tables contain 16,256 updates over the completed steps in the three integrations. The verifier subtracts the kinetic energy before and after each kick using the density of the gas receiving the momentum increment. The largest relative change in the remaining internal energy was $6.1\times10^{-14}$. Deliberately increasing one cell's energy by $10^{-5}$ of the total cell energy triggered the check while the internal energy remained positive. The test isolates the gravity update from the preceding hydrodynamic transport. [Replay of the archived kick tables](energy_recheck.json)

## Sensitivity of the final gas state to the time step

We matched the cells at the common final scale factor and reconstructed gas velocity and internal energy from the momentum and total energy after the last gravity kick. The comparison uses volume-weighted L2 norms and combines all three components of the acceleration and velocity. The same scale factor and units apply to the two differences in each row. [Endpoint reanalysis](endpoint_recheck.json)

| Final field | QUMOND difference on halving the step, relative to the full-step QUMOND norm | Newtonian–QUMOND difference relative to the QUMOND norm | Step-size difference divided by model difference |
| --- | ---: | ---: | ---: |
| Density | 1.53 × 10⁻⁹ | 9.71 × 10⁻⁸ | 0.0158 |
| Peculiar velocity | 2.38 × 10⁻⁹ | 6.62 × 10⁻³ | 3.59 × 10⁻⁷ |
| Internal energy density | 2.00 × 10⁻⁶ | 5.61 × 10⁻⁶ | 0.357 |
| Acceleration | 2.48 × 10⁻⁹ | 0.490 | 5.06 × 10⁻⁹ |

The step-size change is small relative to the total thermal energy, but is 36% of the small internal-energy gap between the models. The acceleration gap is much larger than the corresponding step-size sensitivity. The comparison uses one timestep pair on a fixed mesh and gives no convergence order.

## Build and reproduction

Jobs 1607205 and 1607225 exhausted the 8 GiB allowance while compiling the hydro kernel. Job 1607241 rebuilt the solver at revision 503c957 and linked the matching hydro object from Grammar build 1602168. The source, compiler, command, module interfaces and object hash were checked. Startup required an explicit namelist disabling stellar enrichment. Job 1607260 completed all three integrations, but mesh expansion left no leaves at level 3. The final inputs prescribed a smaller central refinement region and kept the three-level mesh fixed. The final run used the binary built in 1607241. [Binary identity](executable.sha256) · [Kernel identity](hydro_object.sha256) · [Kernel build command](kernel_command.txt)

The [batch script](../../tools/qumond_cosmo_step.sbatch) accepts the full [test revision](revision.txt) and the option `--reuse-1607241` to replay the archived binary. Omitting the option builds the solver. The complete leaf and kick tables are in `/gpfs/kjhan/RAR_QUMOND/runs/qumond_cosmo_step_1607264`. Verify the raw inputs and tables there against `inputs.sha256` and `results.sha256`. The [compact archive checksums](selected_artifacts.sha256) cover the records in this directory.
