# Initial CDM positions in the common L14 volume

The [input comparison](peak_ellipsoid_inputs_2026-12-21.md) found
a 5.22% relative change in the spatial fluctuations of the ΛCDM gas
density when we increased the size of the high-resolution region.
For the same 8,993,080 L14 lattice sites, compare the displacements
and velocities of the particles before the first time step.
This measures how much the input changes even before we solve for
the force on the two meshes.

[The calculation](tools/peak_ellipsoid_cdm.py) uses the single
precision rounding of the GRAFIC reader. The two boxes have the
same shift. Report the rms vector displacement between the two
realizations in L14 cell widths. Compare the fractions of particle
centres and cloud-in-cell stencils that change their integer index.
These fractions are sensitive to crossings very near boundaries.

Independently assign the mass of each common particle to eight
neighbours and verify the total across a padded mesh. Half the L1
difference of the two mass fields divided by total mass measures
how much mass would have to change cells for the fields to agree.
Report the centred density difference on the original mask and
subregions. The calculation omits buffer particles and the external
density. It cannot predict the entire acceleration difference.

## Related launches

All three runs use revision 174aead2 and the effective inputs and
storage estimates in the [launch record](peak_ellipsoid_inputs_2026-12-21.md).
The time limit is three hours and the request is 32 GiB per MPI rank.
Grammar jobs 1800693 (ΛCDM), 1800694 (QUMOND) and 1800695 (Newtonian
gas) must all succeed before 1800696 compares the accelerations.
The CDM analysis only reads initial conditions and can run separately.

## Measurement

[Grammar 1800708](results/peak_ellipsoid_cdm_1800708/summary.json)
finished in 77 seconds with revision c3750194. No snapshots or
backups were written. We verified the two product manifests, the
domain shifts and the membership of every common site.

The rms shift between particle centres is 0.02656 L14 cells. The
99th percentile is 0.05280 and the largest shift is 0.07795.
The cell that contains the centre changes for 3.600% of particles.
The CIC stencil changes for 3.565%. With the mean vector removed,
the velocity difference is 0.08623 km s⁻¹ rms, or 0.7473% of the
old velocity dispersion in three dimensions.

Both CIC sums agree with the total particle count to a relative
tolerance of 10⁻¹³. Total variation over the padded grid is
0.0035813. Moving 0.3581% of the common mass among cells would
suffice to match the two distributions. This metric uses all of
the common mass including contributions outside the old mask.

| Region | Old rms | RMS change | Ratio |
|---|---:|---:|---:|
| Common volume | 0.27391 | 0.00974 | 3.56% |
| Edge | 0.49241 | 0.00911 | 1.85% |
| Interior | 0.13414 | 0.00967 | 7.21% |
| Seven central parents | 0.13381 | 0.00997 | 7.45% |

The first two columns give mass per cell in units of one L14
particle after subtracting each regional mean. The absolute rms
change is similar at the edge and in the centre. The smaller
denominator in the centre explains much of the difference between
the ratios. The sample is truncated at the old mask and excludes
incoming contributions from unselected particles. The different
ratios do not demonstrate a larger numerical error in the centre.
Measure the full acceleration separately in job 1800696.

## Updated post-processing job

Grammar job 1800787 supersedes pending job 1800696. It requires
successful completion of all three original simulations (1800693,
1800694 and 1800695) at revision 174aead2. The [updated comparison](tools/peak_ellipsoid_overlap.py)
at f03a7db1 gathers vectors in the common coordinate order. It uses
a Boolean selection on the expanded mesh when reporting the regional
sample size. The earlier code passed integer indices to a function
that summed the selection. This would have reported the sum of the
indices for the size of the expanded subset. The earlier job was
cancelled before execution. A regression check using three octets at
expanded indices 8, 9 and 4 returned three in each summary and zero
acceleration difference for identical vectors.
