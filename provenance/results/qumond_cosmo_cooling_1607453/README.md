# Radiatively cooling gas in an expanding baryon-only box

Grammar job 1607453 built lagRamses and completed all three integrations on one CPU. Each calculation used the same prescribed gas perturbation in a periodic box of 16 comoving Mpc with a fixed three-level AMR mesh and 1,016 leaves. The Newtonian and QUMOND controls took two steps of 0.02 in supercomoving time, and the QUMOND repeat took four steps of 0.01. The cases evolved from redshift 49 to 48.9371 and saved zero full snapshots. The original cooling operator used the code's UV background and a thermal step limiter of 256. The test exercised cooling with primordial gas. [Effective QUMOND input](qumond/effective.nml) · [Slurm accounting](slurm_accounting.txt)

The original audit failed because Fortran printed the same scale factor with different precision in the cooling log and the gravity tables. For example, the first full-step epoch printed as `2.001259814535897E-002` and `2.0012598145358974E-02` in the two files. The verifier now accepts a difference of up to 16 floating-point spacings at the reference scale factor. Grammar job 1607463 passed the corrected audit on the unchanged outputs. All 8,128 thermal updates removed internal energy. Across the three runs, the largest relative gas mass drift was 1.11 × 10⁻¹⁵, the largest whole cooling call energy residual was 4.63 × 10⁻²² in code units, and the largest cell energy mismatch between the gravity half-kicks after including cooling was 3.97 × 10⁻²³. [Initial audit error](initial_audit_error.txt) · [Replay results](summary.json)

| Endpoint field | QUMOND change on halving the step divided by the QUMOND field norm | Newtonian–QUMOND difference divided by the QUMOND field norm | Step-size change divided by model difference |
| --- | ---: | ---: | ---: |
| Density | 1.12 × 10⁻⁷ | 9.71 × 10⁻⁸ | 1.16 |
| Peculiar velocity | 3.04 × 10⁻⁶ | 6.62 × 10⁻³ | 4.59 × 10⁻⁴ |
| Internal energy density | 1.12 × 10⁻⁴ | 1.00 × 10⁻⁷ | 1.12 × 10³ |
| Acceleration | 1.01 × 10⁻⁶ | 0.490 | 2.06 × 10⁻⁶ |

The table uses volume-weighted L2 norms over matched cells at the common final scale factor. The acceleration and velocity differences exceed their timestep sensitivity at this endpoint. The density and internal energy gaps are below the measured changes from halving the timestep, leaving those differences unresolved in this test. Newtonian baryon gravity serves as the numerical control for the QUMOND evolution. The science comparison requires a separate ΛCDM halo calculation.

The raw run is preserved in `/gpfs/kjhan/RAR_QUMOND/runs/qumond_cosmo_step_1607453`. Check the inputs and executable there against the archived manifests. The raw output hashes were gathered during the subsequent audit because the initial batch stopped before writing an output manifest.

## Paired timestep follow-up

The optional `--cooling-paired` mode of the [runner](../../tools/qumond_cosmo_step.sbatch)
adds a Newtonian four-step integration. The [analysis](../../../tests/check_qumond_cosmo_step.py)
computes the signed field difference QUMOND minus Newtonian at the
common endpoint separately for each timestep. For each quantity it
reports both volume-weighted norms, the norm of the change in the
difference divided by the finer difference norm, and the weighted cosine
between the two difference fields. A zero denominator gives a null ratio.
A change shared by both integrations cancels in the paired difference.
A sign reversal at unchanged norm gives a cosine of minus one.

The existing three integrations cannot yield the paired result. The
new calculation uses the original imposed perturbation and fixed mesh.
Two step sizes measure sensitivity but do not establish convergence
order. The serial gas-only test does not exercise stars, sinks, moving
refinement boundaries, or MPI redistribution. It cannot establish
cosmological zoom accuracy.
