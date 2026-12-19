# Cooling in cells that receive young winds

Grammar 1791850 replayed [1791797](../peak_qmpi_1791797/) from its
centered initial conditions. The isolated executable used the
original cooling solver, including the table at the current step.
A separate call varied only the metal abundance supplied to that
solver. Its result never entered the evolution. The global gas and
particle inventories and the recorded stellar updates matched the
original logs. No snapshot or backup was written.

The twelve measurements in [cool.csv](cool.csv) follow three stars
at steps 194 to 199. Repeated deliveries to one cell share its gas
history. The twelve entries therefore do not represent independent
galaxies. Each repeat of the original cooling calculation gave exactly
the live temperature increment. We subtracted only the mass that
this step's enriched winds left unassigned to the eleven tracked
elements from the amount used for cooling. The earlier gas composition,
density, momentum, energy, clock and stellar sources stayed fixed.

The cells contained 6.47 to 6.77 billion solar masses of gas each.
The input hydrogen density spanned 12.32 to 12.88 per cubic cm.
The code evolves T/μ, initially 8744 to 9167 K here. In one step
it fell by 294 to 506 K. Excluding the unassigned mass increased
the final T/μ by at most 3.28e-9 K, or 3.79e-13 of the baseline
final value. The largest change relative to the cooling increment
was 6.84e-12. A solar abundance control changed the increment by
up to 7090 K.

[mixtures.csv](mixtures.csv) gives a separate sensitivity test.
At each of the eleven abundance knots the calculation places a
coeval population with an assumed initial mass of 1 per cent of
the gas mass in each thermal state. A fraction of the gas is
replaced by its [first million years of winds](../peak_wind_inventory_1791805/),
holding the gas mass fixed. We compared counting the unassigned
component as metal with omitting it from the cooling argument.
The maximum fractional change in final T/μ across the 132 one-step
comparisons was 8.66e-6 at Z = 0.03. At Z = 1e-11 it was 3.12e-12.
These are instantaneous responses to hypothetical mixtures.
The simulation did not evolve those mixtures for a million years.

The first attempt (1791830) stopped at an exact match requirement
on the post-return metal density. The binary replay (1791840) completed
the evolution, then failed the same check during analysis. In two
deliveries, the seed search converted metal density to mass fraction
and back with a one-ULP difference. The final analysis reproduced
that conversion exactly for all twelve cases. Analysis 1791846 also
exposed a mismatch between the default-real solar reference in the
native code and the double precision literal in the initial probe.
The final probe uses the live conversion for both abundances.

This experiment does not constrain the long-term effects of mixing,
the transition to enriched stars, or the rotation curves of resolved
galaxies. The production cooling and stellar prescriptions are unchanged.
