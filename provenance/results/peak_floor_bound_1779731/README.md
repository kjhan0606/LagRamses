# A test of the gas state before cooling in the LCDM parents

Grammar 1779731 checked the executable against build 1772767. Its link
command uses the three thermal objects from build 1760792. We verified
their hashes against the reference list and compared the staged source
with revision 7d29fe97. The same binary and ICs enter both runs.

In patch/cuRamses/cooling_fine.kjhan.f90, the original cooling branch
subtracts kinetic energy, converts pressure to T/μ and limits this value
before solving for its change. Both polytropic terms vanish in these
namelists. The recorded committed change includes the conversion back
from the limited starting temperature. The signed RHS excludes it.
See lines 292–405 and 526–591, cooling_module.f90 and units.f90.

For nonnegative density and nonnegative raw thermal energy the maximum
upward correction per unit code volume is

    (mean density + smallr) × 0.01 K × kB / [mH × scale_v² × (γ−1)].

Here the periodic volume is one. The bound permits every cell to start
at zero thermal energy. The upper temperature cutoff can only decrease
the correction. We compare the [applied minus signed change](../peak_lcdm_heat_1779728/)
against 1.01 times this bound. The extra 1% is a numerical margin.

| Updates | Exceedances | First index from zero | Largest correction / bound |
|---:|---:|---:|---:|
| 7 | 7 | 0 | 1672.44 |
| 28 | 14 | 14 | 14.75 |

The aggregate logs are inconsistent with nonnegative inputs under
these assumptions. A negative raw internal energy before temperature
limiting is a plausible cause. The logs cannot show which cells, how
many, or where the violation originates. They do not establish a bug
in the radiative rate calculation. Do not use either run to calibrate
the thermal state. Job 1779733 applies the same test after 1779724.
Direct measurements before limiting remain necessary.
