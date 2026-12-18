# Composite gas tracer through black hole accretion and jet deposition

In the compact QUMOND input, slot 18 holds the initial level divided by
128. It is a gas mass fraction used for refinement. In the LCDM input the
slot is a mask for the target material. These tags have different meanings.
In particular a threshold of 0.5 would exclude the entire L14 QUMOND tag.

Grammar 1776451 compiled the production scalar selector in a CPU fixture
with the 18-field layout and linked the deposition module. The pre-fix
selector omitted slot 18 with qh_zoom_tracer enabled and rar_birth_level
zero (stop 201). The revised selector passes the default and LCDM cases
and carries this field in the composite case. For a donor tagged 14/128
and ambient gas tagged 10/128, the two cells receive final fractions
12/128 and 94/(9*128). The test checks the scalar densities, momentum and
energy, including the injected kinetic energy.

This test does not evolve black holes. It does not align the cosmological
star and black hole formation domains. The current LCDM mask imposes a
minimum birth level and a tracer cut. The QUMOND input has neither.
A separate matched eligibility rule is needed before a production comparison
with live stellar or black hole populations. The QUMOND refinement tag
cannot identify the mass fraction from a specific level after mixing.
