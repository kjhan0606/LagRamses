# Paired gas measurements around the second peak

Use the start and the first matched snapshot of the L11 pair. Require
exactly one L11 leaf per selected position in both snapshots. Check
the fields on the fixed 33, 257 and 7,153 parent cells within radii
2, 4 and 12. Each cell contributes all 512 of its L11 children.
This selection in space does not follow individual fluid elements.

Compare density contrast, peculiar velocity and acceleration after
subtracting the volume mean of each field. Use the GRAFIC baryon
fields for the initial contrast and velocities in km/s. For differences
between branches use the initial density contrast as a fixed reference.
For velocity scale the initial difference by the ratio of initial
to final expansion factors as a free particle reference. Report
the rms of the change divided by the final rms and the signed cross
term in the squared norm. This ratio is not a fraction of explained
variance. Changes include pressure forces, gravity, numerical transport
and the effects of the two different backgrounds.

Compute the mass-weighted mean T/μ and check positivity on all leaves.
Compare actual clock increments and the local changes in energy
with the heating term through the snapshot. The additional QUMOND
step occurs after the snapshot and must be excluded.
