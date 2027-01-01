# G451 radial acceleration on the full periodic mesh

Grammar job 1916772 reanalysed the gas-only QUMOND output from
run 1804835 at step 621 and redshift 48.982. The job took 341 s
on two CPUs, peaked at 22.6 GiB and saved a table without new
snapshots. The input and output checksums accompany the table.

We deposited the gas from the AMR leaves onto two uniform
meshes of \(256^3\) and \(512^3\) cells in the 741.18 proper kpc
periodic volume. The density deposition conserved the parent
mass and the mass inside the 46.32 proper kpc cutouts. We used
the native cosmological normalization, the same QUMOND
interpolation function and a face-based flux. For each mesh we
solved for the gravity of the full density contrast, the
contrast inside the cutout and the contrast outside the cutout.
All three solves used the full periodic volume. Each split
replaced the excluded part of the volume with gas at the
parent mean density.

We used the two gas peaks and ring axes from the
[uniform exterior field calculation](../g451_ring_env_1916664/).
At 64 azimuths per ring we projected the acceleration relative
to the peak onto the inward radial direction. The table reports
the median of the full field and of each source component. The
nonlinear term is the full acceleration minus the sum from the
two separate solves at each azimuth. The identity applies to
the azimuthal samples. We take the median of each term after
the subtraction.

The full QUMOND acceleration points outward at both peaks.
At 8, 12 and 16 proper kpc the medians differ from the native
AMR medians by 0.57 to 4.49 percent across both meshes. At
those radii the two mesh estimates differ by at most 0.44
percent. For the \(512^3\) mesh alone and radii from 4 to 16
proper kpc, the medians differ from the native medians by
0.61 to 4.14 percent.

On the \(512^3\) mesh from 4 to 16 proper kpc, the exterior-only
medians point outward with 35 to 44 percent of the magnitude
from the full QUMOND solve. The interior-only medians also
point outward and have magnitudes 4.1 to 6.9 times the full
values. The nonlinear term has an inward median with a
magnitude 3.5 to 6.2 times the full value. The Newtonian
forces add at each azimuth to within
\(3.2\times10^{-26}\,\mathrm{m\,s^{-2}}\). All relative Poisson
residuals are below \(8.2\times10^{-12}\).

The measured cancellation isolates the instantaneous
nonlinear gravitational response to the fixed gas distribution.
The comparison probes the early gas field before stellar birth
and the smallest matched radius is set by the uniform meshes.
