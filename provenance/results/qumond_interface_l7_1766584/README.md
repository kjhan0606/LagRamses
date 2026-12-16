# Three-resolution QUMOND interface test at z = 49

Grammar job 1766584 used the same Group 434 executable, low-pass
baryon-only initial fields, fixed central quarter-box refinement region,
zero external field, and adiabatic gas as jobs 1766497 and 1766578.
The three base/fine hierarchies are 16³/32³, 32³/64³ and 64³/128³.
Shared density and three velocity fields at each overlapping level are
byte identical. The z = 49 force fields in the two earlier jobs were
reanalysed together with the new hierarchy using a common 256³ sampled
spectral reference. The new hierarchy advanced one step under Newtonian
gravity and one under QUMOND to exercise the same initialization path.

For each equally weighted fine subface, subtract the spectral reference
averaged over each leaf and difference the fine and coarse residual
vectors. Divide their vector RMS by the reference RMS over the two
endpoints, weighted with the same subface multiplicity.

| Field | 16³ / 32³ | 32³ / 64³ | 64³ / 128³ |
| --- | ---: | ---: | ---: |
| Newtonian | 3.056% | 1.399% | 0.682% |
| QUMOND | 3.494% | 1.476% | 0.691% |
| QUMOND minus Newtonian | 3.508% | 1.479% | 0.691% |

The surface contains 384, 1536 and 6144 subfaces at the three
resolutions. Changing the nonlinear spectral sampling from 128³ to 256³
changes the reference jump by 0.00521%, 0.00364% and 0.00202% of the
respective reference RMS. These differences measure sampling sensitivity
and do not bound the continuum error. The input retains mode magnitudes
through seven and does not test unresolved cosmological power.

The job used one Grammar CPU and 16 GiB with a 30-minute limit. It
completed in 2 minutes 18 seconds and verified input, prior-run, and
output checksums. Its periodic slab regression checked both face
directions along three axes at all three levels, including shuffled
leaves, overlap, and missing cells. The run wrote no RAMSES snapshots
or backups. The diagnostic files and restricted inputs used about
880 MiB.

The residual change combines AMR discretization, source averaging,
force reconstruction and reference sampling. It measures the fixed
initial field at an artificial interface. The later galaxy and its
time-evolving AMR boundaries require separate force-convergence tests.
