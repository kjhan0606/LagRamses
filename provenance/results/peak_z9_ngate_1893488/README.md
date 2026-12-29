# Newtonian gas in the 100 h⁻¹ Mpc parent

Grammar job 1893488 ran two steps at dt = 0.0425 in 75 seconds
including staging. It used the same executable and initial gas
as QUMOND 1795165. The model log reports F and zero live CDM.
The gas mass was 1.00000002426078 in code units. The relative
gravity residual reached 6.00 × 10⁻¹³. The wide energy balance
residual stayed below 7.85 × 10⁻³². Neither kick failed the
original internal energy checks. No dump or backup was written.

The test began at a = 0.01 and ended at a = 0.01001894109011635.
It cannot validate the late solution. The original rank logs are
byte copies for verification against logs.sha256.

## Paired force comparison

Job 1893539 starts from the initial conditions at z = 99. The
older Newtonian z ≃ 49 run used a different executable. The new
run uses revision aced09649d65b7f120789508a8121f2240c4c9a2
and the same executable as both 1893488 and 1795165. Only
use_mond changes from the accepted QUMOND parent. The expansion
history and primordial baryon fields agree. This run isolates
the force law within the prescribed baryon cosmology.

The effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_newton_ztblJz1H/effective.nml`
with SHA256 8cd8e02cc5481549bb36fe3054070309a5eeb3534afed6d57433aa878d258b6e.
The uniform 256³ mesh uses HLLC and γ = 5/3. No finer levels, Jeans
floor, sinks, AGN, dust, or radiation transport are active. Cooling,
a UV background, star formation and stellar enrichment are configured.
The analysis requires that no stars form by the final output. This
is a parent for selecting sites, not a resolved galaxy zoom.

The run requests 16 MPI tasks at 8 GiB each for at most 18 hours,
with shared placement and lower priority. One HDF5 snapshot is
scheduled at the first crossing of a = 0.1 (z ≃ 9). The expected
size is 3.4 GiB, with 10 GiB for all files and 36 TiB free at staging.
noutput = 1, tout = 10¹⁰⁰ and foutput = fbackup = 10⁹.
All 1,448 steps must pass the transport checks. Job 1893552
requires successful completion of 1893539 and the checked snapshot
before computing the volume statistics with revision 29c4ebbab.
