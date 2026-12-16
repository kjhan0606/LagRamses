# Restarted Group 434 QUMOND zoom

Grammar 1764143 and 1764313 each completed four steps with 16 CPU ranks.
The first segment advanced from \(z=99\) to \(z=98.246\) and the resumed
segment reached \(z=97.496\). The two segments used the same QUMOND,
hydrodynamics and chemistry settings. The second segment recovered the
volume-weighted RMS acceleration of the first checkpoint to a relative
difference of about 9.2 × 10⁻¹⁴. Both composite Poisson residuals were
below 10⁻⁹ at every publication. The grid retained 72,006,460 leaves and
produced neither stars nor black holes at these early epochs. Each
segment wrote one HDF5 checkpoint of 15,432,645,264 bytes, with zero
backups. The summary and checkpoint manifests refer to the untouched
run directories under /gpfs/kjhan/RAR_QUMOND/runs.

The separate profiling replay 1764366 recovered the archived force and
iteration counts without writing a new snapshot. The FFT
preconditioner took about 48 per cent of GMRES time and
orthogonalization about 24 per cent. The percentages sum non-overlapping
phases on the longest-running rank for each solve. The estimate
excludes mesh construction and other operations outside GMRES.
