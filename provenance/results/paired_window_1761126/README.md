# Early gas response at three mesh spacings

The two 128^3 calculations start at z = 49 with the same gas fields and a
common prescribed baryon-only expansion. The periodic box spans 25 comoving
Mpc/h. The initial spectrum extends through |j| = 15. The central quarter of
each axis has a second level with half the base spacing. Both calculations
advance 68 steps to z = 46.88733039 (8.246 Myr). The Newtonian member has no
live CDM. The gas evolves adiabatically with no star formation, feedback or
radiative source terms. The density arrays contain the initial and final
base cell averages, including contributions from refined cells. The runs
write no full snapshots or restart backups.

## Checks

Grammar jobs 1760893 and 1760894 took 34 min 58 s and 51 min 13 s.
Both mass drifts reached at most 2.23e-16 in the paired diagnostic. The
largest reported solver residuals were 9.80e-10 and 9.96e-10 or smaller.
See each audit.json for the separate gas energy and thermal checks.
The gas energy diagnostic excludes the gravitational potential energy.
The preliminary two-step test is in ../paired_fft128_gate_1760889.
The per-job manifests describe the original staging and run directories.
The portable checksum list for the files in the present directory is
archive.sha256. File accounting.psv reports Slurm accounting for each job.

## What changes with resolution

* Job 1760898 compares Fourier coefficients of the QUMOND minus Newtonian
  gas density contrast D after volume averaging onto 32^3 cells at matched
  times. The distance is the Euclidean norm of a complex difference divided
  by the norm on the finer mesh. For 7 < |j| <= 15 the distance falls from
  24.726% (32 to 64) to 6.270% (64 to 128). For 0 < |j| <= 7 the corresponding
  values are 0.684% and 0.124%. Changing only the base preconditioner on
  the 64 mesh gives a fractional distance of 8.89e-9 in the upper band.
* Job 1761110 predicts the response from the initial acceleration difference
  and the initial gas density, with no amplitude fit. The prediction uses
  the same 64^3 gas input on 128^3 and 256^3 evaluation grids.
* Job 1761126 compares the direct block averages D with U, the contribution
  from a single matching mode after translating between the two windows.
  The windows include the cell-centre phase and normalized sinc factors.
  See window/response.csv for band norms, distances and angular comparisons.
  Columns mesh and mesh_filtered compare the two finest runs using D and U
  respectively. Column alias128 gives ||D-U||/||U|| on the 128 mesh.
  Column prediction_filtered uses ||P-U||/||U|| on the same mesh. Distances
  in the table are fractions. Angular comparisons use the real part of the
  normalized Hermitian inner product.
* On 64^3 analysis cells the same-mode response at 15 < |j| <= 31 changes
  by 29.06% between the two finest simulations. The prediction differs by
  8.43% from the 128^3 response and has a normalized inner product of
  0.99736. The change from reducing the full field in real space is 12.80%.
  Figure 3 of Paper II (job 1761141) uses unit shells. Distances in a broad
  band come from the complex coefficients pooled across the band.
  The window correction cannot restore modes lost on the original mesh.

The short waves show a coherent response, with substantial numerical
sensitivity. The calculation gives no general convergence guarantee for
AMR boundaries, late-time galaxy formation or the radial acceleration
relation. A cosmology with live dark matter requires a separate comparison.

## Reproduce from saved endpoints

Keep the parent directory structure and the following sibling files.

- ../paired_fft_1760827/{newtonian,qumond}/density.npz
- ../paired_shell_1760240/replay/{endpoint.csv,extended_32.npz,extended_64.npz}

On a Grammar compute node run `bash rebuild.sh trial` from this directory
with a fresh path for trial. The Slurm wrapper in ../../tools/paired_window_replay.sbatch
takes a committed revision and requests one CPU, 10 GiB and six minutes.
The script verifies the archive and regenerates the three-mesh comparison,
the initial prediction, the response tables and the PDF figure. It checks
for byte equality with the archived output. Each analysis directory records
the original software versions. Use the same NumPy, SciPy and Matplotlib
environment and fonts for exact comparisons. The analysis starts at the
saved density arrays and does not rerun the hydrodynamics.
