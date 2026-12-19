# Density conversion for the q_PP executable

The [build log](unit_build.txt) confirms that the executable links the
units and cooling routines in patch/cuRamses. The routines use
m_H = 1.66e−24 g, X = 0.76 and a reference density of 1.88e−29 g cm⁻³.
These replace the hydrogen mass assumed in [1791268](../peak_qpp_cost_1791268/).
With those conventions the hydrogen density needed for the parent mass
criterion at L21 is 3.230, 206.74 and 3230.35 cm⁻³ at z = 0, 3 and 9.
This update does not change the cooling restriction or the minimum
birth level. The reference mass in solar units is the same IC estimate.

The revised wall times use the longer log prefixes identified in
summary.json at 04:41 KST. The median times excluding startup are
233.41 s at q_PP and 248.915 s at l_PP. The late-time projections
still use the assumptions in the earlier note. They are scenarios
for a synchronized mesh and do not predict completion dates.
