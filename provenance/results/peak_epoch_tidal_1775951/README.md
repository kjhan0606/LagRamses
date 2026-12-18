# Force response at fixed evolved gas density

Grammar 1775951 read the 1774530 snapshot at a = 0.020007157295234.
It restored the measured gas mass after normalizing the contrast, then
solved both periodic field equations on that density. The QUMOND volume
RMS acceleration of 6.7994384491e-6 in code units agrees with the native
log to 4.9e-15 fractionally. This checks an integrated statistic. It does
not test agreement at every cell or any AMR interface.

The fixed-density QUMOND to Newtonian RMS ratio is 7.1541. Subtracting
each local mean vector after the solve gives ratios of 5.61 to 8.68
at the six fixed sites within two parent cells. At l_PP the ratios
are 6.339 and 6.342 within two and four cells. These are Eulerian
locations. Each component of a relative acceleration has its own
local mean removed. This statistic does not measure circular speed.

Job 1775950 tested the Newtonian branch against the earlier 1773595
snapshot. Its reconstruction differs from the native RMS by less than
4e-15 fractionally. Its hydrodynamic reconstruction differs from this
run, so the matched comparison uses 1774584 instead. Job 1775953
depends on the latter run's energy check. Job 1775954 then evaluates
both orders of changing force law and density. Only the total ratio
is independent of that choice. Neither gas-only calculation includes
a CDM halo. The separate LCDM comparison requires 1774585.
