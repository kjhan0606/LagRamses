# Preparing the G451 level-13 IC pair

Both models use the verified [G451 geometry](../g451_l13_geometry_1911342/)
at redshift 99. The first MUSIC run writes the six noise caches and the
second reads the same caches. The job checks the original base-grid
phase anchor, the paired mask, the fields for each species, and the
complete level-13 coverage of the 2,015 traced parent cells. The
[noise comparison](../g451_noise_prefix_1911390/) records how the
expanded FFT patches change the shared noise at levels 11 and 12
relative to the existing level-12 run.

Grammar job 1911412 verified the finest-mask coverage code with
synthetic level-12 and level-13 arrays. It used candidate revision
547b37cf33c91e381db1e7962cacf685e65518dd. The source files used by
the test and the generation script were checked against the
published versions. See the [test log](tests.txt).

Scaling the earlier G451 generation by the largest padded FFT volume
gives a peak memory estimate of about 234 GiB. Including the change in
the FFT logarithmic factor gives a wall-clock estimate of about 6.3 h
for the pair. The batch requests one CPU, 384 GiB and up to 10 h.
The calculated GRAFIC and shared-noise footprint is about 129 GiB,
with a 256 GiB storage allowance for the products and workspace.
The job generates initial conditions. The next hydro reader check
requires the resulting verified fields.
