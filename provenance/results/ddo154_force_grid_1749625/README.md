# DDO 154 shared-ring pilot

Grammar 1749625 ran ddo154_reference_grid.sbatch with the revision in
revision.txt and --bends. Both source manifests passed on Grammar.
Verify the archived outputs with sha256sum -c results.sha256.
inputs.sha256 refers to the original run directory. The scripts and
science inputs come from the recorded revision.

No pair passed the 0.03 dex matching cut. At 0.05 dex the same two
contrasts passed in all eight settings. Seven measured rings supply
both contrasts. The QUMOND minus NFW contrast spans 0.01201 to
0.02041 dex for centres at 2.94 and 4.70 kpc and 0.00698 to 0.01322 dex
for centres at 3.53 and 5.29 kpc across 18 discrete haloes and eight
settings. For the continuous halo search the minimum bend distance
falls within 2.024 to 3.161 under diagonal errors and 2.720 to 4.232
under an assumed 1 kpc exponential correlation. Distances quantify
model separation under assumed errors only.

## Joint feasibility against CB1989

Each contrast alone admits QUMOND within the tabulated speed intervals.
Requiring one speed per shared ring leaves a positive minimum maximum
absolute residual in both contrasts considered jointly. All 18 fixed
NFW cases admit a joint solution for each setting.

|Gas height (kpc)|Box (kpc)|Mesh per side|QUMOND residual (dex)|
|---|---|---|---|
|0.20|64|256|0.005484|
|0.20|64|512|0.005971|
|0.20|64|1024|0.006372|
|0.20|128|1024|0.005904|
|0.65|64|256|0.000276|
|0.65|64|512|0.000411|
|0.65|64|1024|0.000504|
|0.65|128|1024|0.000345|

The thick gas model nearly removes the mismatch. The interval test
does not measure a rejection probability or fit the full curve.
Check disc thickness, beam response, deprojection and empirical
covariance before interpreting the difference. The periodic reference
fields do not establish AMR accuracy or test cosmological galaxy formation.
