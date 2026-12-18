# Native QUMOND and Newtonian histories at the same cosmic times

Job 1773081 read copies of rank-zero logs for the first four completed
steps of 1772914 and 1773038. The copies extend to different times.
The audit stops before step index 4 in both. The input manifests include
the common executable, GRAFIC fields and stellar tables. The effective
namelists differ only in use_mond. Both models have the same baryon-only
GR transfer, background, 256³ periodic grid and gas physics.

The global rms force ratio was 9.17148 at initialization and 9.20667 at
a = 0.0100759619. Both branches logged identical integration times and
scale factors throughout this interval. After the initial solve their
density fields can evolve differently. The ratio neither predicts a local
disc acceleration nor compares either model with LCDM.

Job 1773087 requires both verified snapshots. It checks every step and
measures the QUMOND minus Newtonian gas contrast on the grid and at
54 fixed sites. Splitting the evolved difference at integer Fourier radii
4 and 112 separates scales in the final field. Nonlinear mode coupling
precludes interpreting that split as independent evolution of each band.
