# Response to short initial waves in the baryon-only gas pair

The numerical experiment changes the spherical cutoff of the initial density and velocity fields from mode length 7 to 15. The gas pairs share the dense transfer function, random phases and expansion history. The initial gas fields are identical within each pair. Newtonian gas isolates the change in the force law. The control contains no live cold dark matter and cannot measure the difference between galaxy populations in Lambda CDM and QUMOND.

The side of the box is 25 comoving Mpc/h. A fixed refined patch covers the central quarter along each axis. The 68th update reaches z = 46.887330 after 8.24636 Myr. The initial redshift is 49. We compare volume averages on the same 32 cubed mesh, using both signs of the Fourier wavevectors in the spherical bands with no Nyquist plane. The separate [epoch comparisons](audit/epochs.csv) interpolate to common scale factors on a 16 cubed analysis mesh. The two averaging scales differ.

## Results

Define D as the QUMOND density contrast minus the Newtonian contrast. Each relative distance divides the norm of the complex difference by the norm in the reference run. Both runs include identical added initial modes within each force comparison.

| Band in mode length | Cutoff change on 32 cubed | Cutoff change on 64 cubed | Mesh change at cutoff 15 | Initial acceleration prediction on 64 cubed |
|---|---:|---:|---:|---:|
| (0,7] | 0.000225% | 0.000313% | 0.684% | 4.63% |
| (7,10] | 0.0860% | 0.0894% | 15.43% | 7.47% |
| (10,15] | 0.0736% | 0.0934% | 39.63% | 24.01% |
| (7,15] | 0.0824% | 0.0905% | 24.73% | 14.20% |

The last row pools the two preceding bands. The first two columns compare D for cutoff 7 against D for cutoff 15 on the stated grid. The final two columns use the 64 cubed run with cutoff 15 as the reference. The prediction integrates the initial acceleration difference to second order in time. The [original narrow-band calculation](../paired_modes_1760189/) defines the initial acceleration calculation and the Fourier window.

On the finer mesh the added band contains 12,728 signed modes. Changing the cutoff changes the initial density contrast by a norm of 1.551e-8. At the final epoch the QUMOND and Newtonian fields change by 1.712e-8 and 1.621e-8. The cosine of the angle between the two complex changes, using the real inner product, is 0.999907. Subtraction leaves a change of 9.407e-10 in D, compared with a norm of 1.039e-6 for D at the extended cutoff. This cancellation depends on the weak incident power in the band and the adopted realization. It cannot establish convergence of the absolute short-wave amplitudes or independence from the initial spectrum in general.

## Verification

Grammar 1760232 tasks 4 and 5 used the same initial gas files on the 64 cubed base grid. The two calculations took 30 min 38 s and 63 min 04 s. Both completed with 68 updates, no snapshots and no backups. Input production and the 32 cubed comparison are documented in the [earlier archive](../paired_modes_1760189/extension/). The new calculation uses the same [initial mode generator](../paired_modes_1760189/extension/inputs/). The evolution logs and effective namelists are under newtonian and qumond. The raw density and energy records remain under /gpfs/kjhan/RAR_QUMOND/runs/paired_dense_1760211/6 on Grammar.

Grammar 1760240 ran 46 tests and matched the gas inputs and time grids in all four pairs. The [diagnostics](audit/audit.json) bound each worst relative Poisson residual below 1e-9 in the new pair. The maximum relative drift of the gas mass on the restricted mesh was 2.23e-16 or less. The temperature divided by mean molecular weight remained above 31 K. Check [the full endpoint table](audit/endpoint.csv) for the spectral amplitudes. The original checksums in audit refer to the calculation directories on Grammar.

Grammar 1760639 recomputed the amplitudes and distances from cell averages using a different averaging order and full complex Fourier transforms. The 16 checks include both cutoffs on both base meshes, the common mesh comparison and the initial acceleration prediction on the finer mesh. The script checks the changes before normalization for small signals. The [replay table](replay/extra.csv) separates each gas response from the difference. The clock file describes the original narrow calculation. The extended calculations used the same clock and cutoff 15.

Run `sha256sum -c archive.sha256` at the top of the archive. Run `sha256sum -c artifacts.sha256 inputs.sha256` within replay. To repeat the analysis on a compute node, copy the two Python files, four NPZ files, and endpoint.csv from replay to a fresh directory. Run `python3 paired_replay15.py` with NumPy. No hydrodynamical executable is needed for the replay. The calculation excludes cooling, star formation and feedback. It does not demonstrate convergence across arbitrary adaptive boundaries or measure a galaxy rotation curve.
