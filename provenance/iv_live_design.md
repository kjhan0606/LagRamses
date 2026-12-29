# Response of one DDO 154 gas disc to a uniform Newtonian external field

Use the same [128³ gas seed](results/ddo154_live_qumond_1766980/)
in all three branches. The equilibrium candidate was prepared for
QUMOND without an external field. Imposing a field suddenly measures
a transient response. Initial disequilibrium can differ between
branches. The [previous experiment](results/ddo154_live_pair_1772613/)
instead used different gas seeds. Keep the same fixed stellar density
and zero fixed gas density in all runs. Use the archived NFW density
only for the Newtonian control. For a fixed Newtonian halo a uniform
acceleration cancels in a freely falling frame. One run supplies both
field strengths in this control. No external tidal gradient is applied.

Use the full QUMOND solve with a uniform Newtonian vector normal to
the disc in the positive z direction at 0.003 and 0.03 a₀. Use the
archived lagRamses CPU binary c535cd66f, a 20 kpc periodic box, LLF
fluxes with zero slopes and the adiabatic equation of state. This
isolates the immediate gas response. The fixed stars, finite box,
numerical diffusion, initial seed and lack of cooling and feedback
limit physical interpretation. This control cannot measure the
environmental response of a cosmological halo.

Require successful first-step checks of all three branches before
a 20 Myr run. Check the saved force against the discrete reference
for the initial density to relative L2 error below 1e-7 at step one.
Also record the error for the density after the hydro update. At
20 Myr require this latter error below 0.002. Verify positive gas
density and internal energy and mass conservation to 1e-8.

Measure D from the inner three and outer three of the seven previous
rings, omitting the middle ring at 210 arcsec. Use 4.04 Mpc and do
not fit to observed speeds. Take the azimuthal median of midplane
gravity and the mass weighted mean azimuthal velocity in full columns
one grid cell wide. Compare the change in D from weak to strong
external field for both the force and the gas. For matched density
and force times, recompute the field after the hydro update. Record
actual times separately because the integrator can overshoot the target.
A 20 Myr evolution probes a small fraction of an orbit. No result
from these short runs establishes a steady rotation curve.
