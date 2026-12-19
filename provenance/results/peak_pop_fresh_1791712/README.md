# First primordial ejecta on an adaptive QUMOND mesh

Grammar 1791712 repeated the [182-step experiment](../peak_pop_fresh_1791697/)
from the initial conditions and evolved 200 intervals of 0.0025.
It kept the 19-field binary, single MPI rank, solver settings, seed,
birth criterion and 1/32 source widths. Only the stop and dump steps
changed. The final output occupied 44,502,760 bytes. No backup was made.

The zero-metal prescription interpolates log lifetime against log
initial mass. The upper mass limit of 100 solar masses lies between
80 (3.012 Myr) and 120 (2.521 Myr). The resulting lifetime is
2.731012 Myr. The first positive interval ran from 2.721172 to
2.736064 Myr. The oldest stellar population reached 2.914904 Myr.

All 85 stellar particles formed at zero metallicity. The log records
8,244 primordial updates. Eight particle slots accounted for all 80
positive returns. Each particle represents a stellar population.
These counts do not measure the number of individual explosions.

| Quantity | Measured value |
|---|---:|
| Mass returned to the gas (solar masses) | 14,114,730.54 |
| Stellar source energy (erg) | 2.5923147408644297e56 |
| Gas thermal energy increment at deposition (erg) | 2.5923147408644058e56 |
| Final gas metal mass (box units) | 8.46018e-8 |
| Maximum gas plus stellar mass drift (box units) | 7.99e-15 |
| Maximum monitored field residual | 9.89e-10 |

The check joined each source and gas update by rank, level, particle
slot, target cell and age. It compared the mass lost by stars with
the gas gain, verified all 90,684 element records (including zero
transfers) and subtracted the kinetic energy of the returned gas
from the total energy increment before cooling. The thermal energy
test used a per-interval relative tolerance of 1e-7.

The dense synthetic box tests the transfer of mass and energy.
The absolute yield and energy sums depend on its artificial stellar
population. They do not predict yields for any observed galaxy.
All births remained at zero metallicity, so the experiment did not
exercise a transition to stars with small positive metallicity.
No black hole formed. The distributed and restarted composite paths
still exclude primordial returns.
