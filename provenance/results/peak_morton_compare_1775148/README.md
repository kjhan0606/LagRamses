# Fixed source comparison with the earlier FFT binary

Grammar 1775148 verified the build manifests of 1760792 and 1775113
and checked that both used the same Fortran test source. For each
preconditioner setting all eight two-level and four three-level rows
agree in the printed regional force errors. The source residuals can
differ. Across the eight FFT comparisons per setting, the largest
absolute difference in the reported residual or relative force metric
is 8.865e-14. These builds span source revisions. Matching this test
does not isolate the key width or prove identical trajectories.

Verify the compact files with `sha256sum -c artifacts.sha256`.
Inputs are the two original builds on Grammar. See the adjacent
peak_morton_build_1775113 report for remaining AMR interface errors.
