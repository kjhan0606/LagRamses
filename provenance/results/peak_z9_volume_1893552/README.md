# Contraction at redshift nine with matched baryon initial conditions

Grammar job 1893552 measured the growth rate of the gas rms radius
at every centre in the uniform \(256^3\) parent. The apertures have
radii of 115.8 and 231.6 proper kpc. The measurement includes the
Hubble flow. Counts refer to grid centres in one periodic volume.

| Run | Smaller aperture | Larger aperture | Both apertures |
| --- | ---: | ---: | ---: |
| QUMOND 1795165 | 321,345 | 323,599 | 262,710 |
| Newtonian baryons 1893539 | 0 | 0 | 0 |
| ΛCDM 1798809 | 555 | 0 | 0 |

QUMOND and the Newtonian baryon control use the same executable,
initial gas, expansion history, and time step. The effective
namelists differ only in the gravity switch. At redshift 8.9969
the QUMOND count at both radii corresponds to 1.56587% of all
centres. The Newtonian minimum of \(d\ln r_{\rm rms}/d\ln a\) is
0.991 at each radius to the quoted precision. The comparison
isolates the force law in the baryon-only parent at the adopted
time step. Convergence of the contraction fraction at a smaller
time step remains open.

The [measurement](volume.json) matches the [source hash](source.sha256).
The analysis used lagRamses revision
`29c4ebbabf541931e4bae597c29843376f89db2e`.
[Slurm accounting](slurm.psv).
