# Acceleration at fixed ΛCDM gas density

At the ΛCDM peak we compare three fields on the same ring. Newtonian
gravity uses gas alone or the gas and CDM together. QUMOND uses only the
same gas. The [table calculation](ratios.py) measures how often the
QUMOND median lies between the two Newtonian medians. The result uses
the full hemisphere. Every median must point inward and the ranking
must hold on the 256³ and 512³ meshes with 128, even 64 and odd 64
azimuths. We count equality with the Newtonian total as reaching the
total. A missing ordering includes a nonpositive median or disagreement
across meshes or azimuth samples.

For each mesh we also report the weighted 10th, 50th and 90th
percentiles of the per-plane ratios at 128 azimuths, conditional on all
three inward medians. The ratios compare instantaneous peculiar
accelerations. A ratio of unity does not establish a circular orbit.
The [analysis](ratios.sbatch) reads only the compact measurements and
their provenance. It creates no snapshots.
