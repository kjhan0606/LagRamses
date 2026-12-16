# Resolution of QUMOND forces with a shifted AMR region

Grammar job 1766614 repeats the shifted-patch test of job 1766607 at
higher resolution. The quarter-box refinement region is displaced by
one quarter box in x while the baryonic initial density and velocity
fields remain fixed. The two hierarchies use 32³/64³ and 64³/128³
base/fine cells at z = 49. They use the same Group 434 executable,
low-pass baryon-only GR seed, zero external field and adiabatic gas.
Shared level-6 density and three velocity files are byte identical.
The centered and shifted high-resolution native leaf geometries match
after the periodic shift of one quarter of the box.

The diagnostic subtracts the common 256³ spectral reference averaged
on each leaf and differences the fine and coarse residual vectors.
It divides the vector-jump RMS by the reference RMS at the paired
subface endpoints. The two hierarchies sample 1536 and 6144 equal-area
fine subfaces, respectively.

| Field | Shifted 32³/64³ | Shifted 64³/128³ | Centered 64³/128³ |
| --- | ---: | ---: | ---: |
| Newtonian | 1.537% | 0.746% | 0.682% |
| QUMOND | 1.683% | 0.784% | 0.691% |
| QUMOND minus Newtonian | 1.688% | 0.785% | 0.691% |

The 128³-to-256³ nonlinear reference change gives a QUMOND jump of
0.00482% and 0.00369% of the reference RMS for the shifted intermediate
and high hierarchy. The reference sensitivity does not bound the
remaining continuum error. Ratios in different patch positions are
normalized on different physical interfaces. The error includes
source averaging, force reconstruction and spectral sampling.

The job completed in 2 minutes 21 seconds with exit code zero using one
Grammar CPU and 16 GiB. The periodic-face regression, exact AMR geometry
registration, input and output manifests, and prior manifests passed.
It used about 880 MiB for restricted initial fields and diagnostic leaf
tables, and wrote no RAMSES snapshots or backups.

The calculation describes two prescribed patch locations in a fixed
initial gas field with modes through seven. A galaxy zoom requires
separate convergence tests with evolving refinement and the small-scale
power relevant to its rotation curve.
