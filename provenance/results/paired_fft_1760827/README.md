# FFT preconditioning of the periodic composite gas calculation

On Grammar the 68 QUMOND updates took 6 min 25 s with FFT preconditioning and 63 min 4 s with diagonal preconditioning. In the short wavelength band the change in the QUMOND minus Newtonian density contrast was 8.89e-9 of the original signal. The measured sensitivity to mesh spacing therefore warrants a finer mesh calculation.

## Controlled comparison

The periodic 25 comoving Mpc/h cube contains adiabatic baryons starting at redshift 49. A 64 cubed base mesh with the central quarter refined along each axis gives 290816 leaves. The same GRAFIC density and three velocity files, 14146 signed Fourier modes with lengths up to 15, fixed time interval, and expansion history enter both runs. The [reference calculation](../paired_shell_1760240/) specifies the initial conditions and independent checks. The Newtonian control contains no cold dark matter. Neither branch models star formation or cooling. The test measures early gas evolution only.

The optional RAR_QUMOND_FFT_PRECOND=1 setting applies an inverse periodic seven-point Laplacian on the base grid, interpolates the correction to fine cells, and applies a weighted Jacobi correction. GMRES still evaluates the full conservative subface operator and enforces the original residual bound. The [build](build/) records solver revision 8e0319ab, the diagnostic patch, compiler and checks with both settings. The [staged inputs](launch.txt) and the [Grammar accounting](accounting.psv) identify the two-step check and two full runs at runner revision b5f44214.

| Quantity | Newtonian gas | QUMOND gas |
|---|---:|---:|
| Original GMRES iterations | 23986 | 52741 |
| Accelerated GMRES iterations | 767 | 1645 |
| Original Slurm wall time in seconds | 1838 | 3784 |
| New Slurm wall time in seconds | 264 | 385 |
| Original / new elapsed time | 6.96 | 9.83 |
| Largest relative change in RMS acceleration | 1.063e-10 | 1.504e-10 |
| Largest absolute change in final base density | 7.33e-15 | 1.064e-12 |
| Largest new relative Poisson residual | 6.58e-10 or less | 9.91e-10 or less |

Each timing is one observation on a single CPU with the queue wait excluded. Different host nodes and node loads limit portability. Counts include 69 field evaluations and both Poisson solves in QUMOND. Each acceleration statistic compares the volume-weighted root mean square over the leaves at equal times and takes the maximum relative change over the history. It gives no bound on single-cell errors. Densities use the cosmic mean as the unit. Both restricted gas masses drifted by at most 2.23e-16. The minimum temperature divided by mean molecular weight stayed above 31 K. Neither calculation wrote snapshots or backups.

## Spectral test

Let D be the vector of complex QUMOND minus Newtonian density contrasts after volume averaging onto the same 32 cubed mesh. The [comparison](compare/comparison.json) divides the norm of the change by the norm of the diagonal-preconditioned D at cutoff 15. The last column divides the solver change by the previously measured norm of the change from cutoff 7 to 15. The last row pools the two preceding bands.

| Mode length | Signed modes | Solver change | Cutoff change | Solver / cutoff |
|---|---:|---:|---:|---:|
| (0,7] | 1418 | 1.725e-9 | 3.128e-6 | 5.513e-4 |
| (7,10] | 2750 | 7.089e-9 | 8.939e-4 | 7.930e-6 |
| (10,15] | 9978 | 1.236e-8 | 9.343e-4 | 1.323e-5 |
| (7,15] | 12728 | 8.885e-9 | 9.054e-4 | 9.814e-6 |

At cutoff 15 the 32 to 64 mesh change in the pooled band was 0.2473. The solver test alone cannot establish spatial convergence. The result applies to one realization, a fixed refinement boundary, and a single rank. An evolving AMR hierarchy and galaxy rotation curves require separate tests.

## Reproduction

Check the packaged files with `sha256sum -c archive.sha256`. The other manifests keep the original paths on Grammar. The compressed logs retain the Fortran output. The [Newtonian](newtonian/audit.json) and [QUMOND](qumond/audit.json) audits include the clock, gas budgets and iterations. The small NPZ files retain the two endpoints and clocks for the Fourier comparison. From the archive directory, on an allocated CPU with NumPy and SciPy and the adjacent reference archive, run

```bash
PYTHONPATH=compare/tests python3 -B compare/provenance/tools/paired_fft_verify.py compare . ../paired_shell_1760240/replay
```

The comparison uses the same three input clocks and checks the initial density arrays exactly. The original time histories for the new solver are under /gpfs/kjhan/RAR_QUMOND/runs/paired_fft_1760792_b5f44214 while the finer comparison is in progress.
