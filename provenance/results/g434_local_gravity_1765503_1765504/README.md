# Group 434 gravity contrast within the initial zoom

Grammar 1765503 completed the Newtonian baryon-only control at
a = 0.01046884562391525. The control starts from the same baryonic
initial fields and expansion history as the QUMOND reference and
takes the same 24 coarse steps with a 0.085 supercomoving time
interval. It writes one HDF5 checkpoint and no backups. The
checkpoint remains on GPFS.

Grammar 1765504 compares it against QUMOND job 1764616 using
matched native leaf coordinates and child flags. The comparisons
cover 54,902,550 leaves in the initial zoom mask and 17,103,910
outside. The RMS normalization uses the same leaf volumes and
fine QUMOND reference for the gravity and timestep differences.
The timestep comparison comes from job 1765341 comparing
intervals 0.085 and 0.170 from the common checkpoint.

|Field|Zoom gravity contrast divided by QUMOND field norm|Zoom timestep change divided by gravity contrast|Outside timestep change divided by gravity contrast|
|---|---:|---:|---:|
|Gas density contrast|0.07741|2.204e-4|1.744e-4|
|Gas velocity|0.7975|3.127e-5|2.050e-5|
|Specific internal energy|2.189e-5|5.833|22.42|
|Acceleration|0.9839|8.486e-6|4.403e-6|

The two runs differ in gravitational evolution after the initial
condition, so their corresponding gas distributions can also
differ at the final epoch. The force comparison measures the
combined consequence of changing gravity in a baryon-only
calculation with the same background. It does not replace the
matched-redshift Lambda CDM comparison, which includes dark
matter and a different initial cosmological history.

Force, density contrast and velocity meet the adopted 0.1
timestep-to-signal criterion in both regions. Specific internal
energy fails in both. The small thermal difference therefore
cannot support a thermal interpretation at this time resolution.
The quantities describe this measured timestep change and this
epoch, rather than a vanishing-step convergence estimate. Neither
star formation nor a resolved galaxy has occurred by this epoch.
