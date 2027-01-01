# Group 434 ΛCDM and FDM forces before collapse

Grammar job 1918830 completed in 3 min 2 s. The calculation used
the [stored ΛCDM output](../lcdm_g434_fullphysics_epoch_1767665/README.md)
from job 1767665 and the stored wave output from job 1767746. Both
outputs are at redshift 85.872308 in the same periodic 25 comoving
Mpc/h box. The source checks verify both HDF5 files and their unit
records. The two IC histories share the archived parent white-noise
file and use model-specific transfer functions. The wave history uses
an axion mass of \(10^{-22}\,\mathrm{eV}/c^2\).

The analysis assigns gas and wave mass by AMR leaf volume and CDM
particle mass by cell-centred cloud-in-cell deposition. Each total
density includes the gas and the model's dark component. The
reconstruction applies the same seven-point periodic Poisson operator
and fourth-order force stencil to both density fields. The analysis at
128³ first sums eight adjacent mass cells of the 256³ reconstruction.
All differences below are divided by the wave force RMS in the
indicated band.

| Wavenumber in h/Mpc | Difference at 256³ | Difference at 128³ |
| --- | ---: | ---: |
| All modes | 7.723% | 6.825% |
| \(k<1\) | 2.880% | 2.880% |
| \(1\le k<2\) | 6.850% | 6.850% |
| \(2\le k<4\) | 11.840% | 11.845% |
| \(4\le k<8\) | 39.114% | 38.585% |

Modes with \(k<1\,h\,\mathrm{Mpc}^{-1}\) account for 88.92% of the
wave force variance at 256³. The phases are closely aligned on these
scales, with a force cross-correlation of 0.99988 and a ΛCDM force RMS
2.43% larger than the wave result. At 256³ the isolated gas and dark
contributions to the difference are 0.866% and 7.102% of the total wave
force RMS. Each contribution represents the norm of a vector field.

The [same-grid HJM check](../fdm_g434_hjm_restart_1768465/README.md)
gives a 2.962% full-field difference at 256³ at the same redshift.
That comparison estimates the difference between two FDM numerical
representations. The ΛCDM and FDM histories also differ in refinement
and thermal physics. The ΛCDM evolution uses adaptive refinement and
cooling. The wave evolution uses an adiabatic gas on a uniform 512³
mesh. Particle sampling and mass assignment can affect the short-scale
difference. Both snapshots precede stellar and sink formation. The
measurements concern the pre-collapse force field.

The [full statistics](comparison.json), [input manifest](inputs.sha256),
[source checks](source_checks.txt), [runner](job.sbatch), and
[Slurm accounting](accounting.psv) document the reconstruction.
The compact archive passes the original [artifact checks](artifacts.sha256).
