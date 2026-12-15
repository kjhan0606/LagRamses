# Transfer replacement and grid refinement in the z49 gas pair

The early evolution calculation uses the same 1,418 modes as the [initial-condition comparison](../parent_signs_1759162/README.md). The initial density and velocity of the two gas-only models come from a single set of GRAFIC files at each resolution. Both use the GR baryon transfer from job 1272226, the common archived noise and the same prescribed expansion. Replacing the table changes both fields. The reference LCDM branch retains the previous gas and live CDM inputs. The standard branch has a different background.

Job 1759177 at eaa2bd5e prepared the three grids. The block restriction of the full inverse transform agrees with the Fourier window and phase calculation to within 1e-12 in relative norm before rounding. For the first two grids, jobs 1759182_0 through 1759182_3 at 47240bd9 evolved the new fields on fixed 16/32 and 32/64 meshes. Both meshes leave the central quarter of each side refined by a factor of two. The runs used 68 synchronous steps of 0.02 in code units. The periodic composite solver uses a tolerance of 1e-9, zero external field, and a constant physical acceleration scale of 1.2e-10 m/s². An adiabatic monatomic gas is evolved with LLF and the experimental sonic limiter. Cooling, feedback, metal evolution, sinks, dust and radiation transport are disabled for the early gas diagnostic. No snapshots or backups were written.

Job 1759197 at 4f8093a6 passed 37 software tests. The analysis checked the force histories, clocks, matching fields, flux budgets, leaf identities and thermal extrema. For the dense gas pair on the 32/64 mesh the limiter never activated. The previous LCDM result has a limiter activation fraction of 0.999783, and the code thermal energy ratio 2.378 exceeds the 1.276 bound for resolved smooth compression. The elapsed times from redshift 49 to 47 are 7.784 Myr for the gas-only models and 3.080 Myr for LCDM. Do not infer a gravity preference from a direct comparison of the three growth factors.

At redshift 47, RMS density growth on 32/64 is 4.129 per cent for Newtonian gas and 10.178 per cent for QUMOND with dense initial conditions. Let D be the complex gas contrast vector in QUMOND minus the Newtonian gas vector. The relative change in D uses the norm of the difference divided by the norm of the dense 32/64 result. The calculation compares like modes after volume averaging onto a 16³ grid. For changes of initial conditions both terms use the finer mesh. For spatial refinement both use the dense input. These are sensitivity measurements, not independent error bars.

| Integer mode length | Initial conditions (%) | Grid refinement (%) |
|---|---:|---:|
| (0,3] | 2.63 | 1.57 |
| (3,5] | 9.58 | 18.96 |
| (5,7] | 7.91 | 40.92 |
| (0,7] | 2.77 | 2.99 |

Run `python dense_brackets.py` in the brackets directory with NumPy. The independent real FFT reconstruction in Grammar 1759224 reproduced the 40 density growth rows and 64 response distances in the audit from the saved scale-factor brackets. The code verifies density measurements only. The energy and solver checks require the raw logs. The GPFS paths recorded in the manifests refer to the original resources. Raw gas fields and output histories remain under /gpfs/kjhan/RAR_QUMOND. The 64/128 dense comparison is separate and is not included in the numbers above.
