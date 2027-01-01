# G451 fixed-gas gravity in the full periodic volume

Grammar job 1917118 read the verified early ΛCDM and QUMOND
checkpoints at redshift 48.98211. Neither contains stars or black
holes. The job finished in 505 s on two CPUs, reached 21.7 GiB peak
memory, and wrote the compact force table. The previous cutout
calculation and QUMOND parent solve are bound by the input checksums.

We used periodic \(256^3\) and \(512^3\) meshes in the same 741.18
proper kpc parent volume. AMR gas mass was deposited conservatively
and CDM was deposited with cloud-in-cell weights. The two meshes
agreed on the enclosed source masses. We calculated the Newtonian
forces for the ΛCDM gas with and without CDM and solved QUMOND for
each model's gas alone. The physical Poisson conversions agreed
between the two cosmologies. The QUMOND result at the QUMOND peak
recovered the earlier parent calculation on both meshes.

We sampled each field at 64 azimuths on rings in the gas angular
momentum planes through both tracer-selected density peaks. The
peaks are separated by 43.32 proper kpc. Each radial acceleration
is relative to the force at the centre. Positive medians point
inward.

At the ΛCDM peak, the Newtonian force from gas and CDM on the
\(512^3\) mesh differed from the native ΛCDM median by 0.40 to
8.07 per cent at 8, 12 and 16 proper kpc. At 8 proper kpc, the
ratio of QUMOND on the ΛCDM gas to Newtonian gravity with CDM was
1.26 to 1.49 in the three earlier cutouts and 0.824 to 0.830 in the
full parent volume. Across the three radii shared by the two
parent meshes, the ratio ranged from 0.768 to 0.830. The comparison
includes the surrounding density and the parent boundary conditions
in both force laws.

With the ΛCDM peak and ring plane fixed, replacing the ΛCDM gas
density with the QUMOND gas density changed the QUMOND medians
from inward to outward at the same three radii. With the ΛCDM
gas held fixed, evaluating QUMOND in the QUMOND peak frame also
changed the medians from inward to outward. The four source and
frame combinations are in the table. The calculation measures
instantaneous gravity at the pre-stellar epoch.
