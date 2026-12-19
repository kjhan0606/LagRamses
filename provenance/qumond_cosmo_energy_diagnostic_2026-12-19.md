# Energy diagnostic in the QUMOND zoom

The rank-zero log of calibrated QUMOND job 1782177 reports `epot=0` and
`econs=0.0513` at main step 8. Astra checked the source used by the actual
1776581 build, not just the unpatched RAMSES source. Its build log selects
`patch/cuRamses/update_time.f90`. The adaptive loop resets `epot_tot`, and
the composite publication path bypasses the ordinary `force_fine` potential
energy accumulation while separately publishing and applying the composite
force. The zero therefore indicates that this legacy potential-energy field
is not accumulated on that path; it does not say that gravity is zero.

With that field zero, the printed diagnostic compares the logged gas total
energy value with its initial value. The approximately 3.79e-12 initial and
4.20e-12 step-8 values reproduce the displayed ratio to its printed precision.
This ratio is neither a measurement of full QUMOND energy conservation nor a
standalone five-per-cent conservation failure. It also does not demonstrate
that total energy is conserved. Cooling, expansion and gravitational work
must be handled in a physically defined balance before such a claim.

The global inventory and input/output checks can separately test gas mass,
positive internal energy, solver residuals and the declared cooling clock.
For example, the earlier nine-step pilot 1776625 reports gas mass drift of
about 6.1e-13 and no stars or sinks. That test does not establish stellar or
AGN energy accounting, nor does it validate a late-time galaxy simulation.
Assess calibrated run 1782177 from its own completed checks rather than
assuming it has passed because the earlier pilot did.
