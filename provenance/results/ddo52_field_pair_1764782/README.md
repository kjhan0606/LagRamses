# DDO 52 development mock recovery

Grammar 1764782 used development seed 521501 and the pinned generator
revision recorded in revision.txt. The QUMOND, photometric NFW,
local vector law and smooth force inputs shared the same noise
realization, smooth gas brightness profile, 8 km/s input dispersion,
geometry and instrumental settings. Each spectrum uses the natural
LITTLE THINGS spatial beam and channel setup. The fit kept the
representative inclination and position angle fixed. All four fits
returned twelve rings and pressure estimates. The raw and fitted
data remain on GPFS. The compact archive retains the recovered
values, input parameters, and manifests. The run took 12 min 14 s.

The full-ring QUMOND minus NFW bend was −0.05391 dex at input and
−0.11699 dex after fitting and re-estimating the pressure correction.
Restoring the imposed pressure after the velocity fit gave −0.11443
dex. In the two major-axis sectors, the force contrast changed from
−0.12306 and +0.03215 dex at input to −0.09346 and +0.01364 dex in
the masked spectral moments. The latter contrasts use a separate
sector estimator without a fitted pressure correction. The smooth
force input with zero curvature returned +0.02179 dex after fitting
and estimating pressure.

The result measures the transfer for one specified velocity and
brightness prescription and one shared noise draw. The observed
gas clumps and noncircular motions are outside the mock. The
development draw is excluded from independent noise calibration
and held-out estimates of detection or false-alarm rates.

The fitted ring tables retain the original 3DBarolo column padding.
