# Torque response from the same gas initial conditions

At a = 0.020007157295234, compare QUMOND (q) with Newtonian gas (n).
The two runs have identical IC files and binaries. The only difference
in their effective namelists is use_mond. Both omit CDM. See 1776848
for the separate comparison with ΛCDM and 1776840 for the window.
In each two-letter key, the first letter selects the force law and the
second selects the evolved gas used for both gravity and mass weighting.

At 8192 random positions with a window width of one cell (11.58 kpc),
the median magnitude ratio and median angle are 105.59 and 37.83°
for qq versus nn. Holding the gas fixed gives 12.72 and 12.32° for
qn versus nn, and 7.02 and 7.09° for qq versus nq. For a width of two
cells, qq versus nn gives 99.68 and 32.48°. The vector cosine computed
across all sites is only 0.022 at one cell. Large torques dominate
that statistic. The interaction term has 0.92 times the norm of the
full difference, so an additive attribution depends strongly on the
order of gas and gravity substitutions. These are overlapping Eulerian
windows in diffuse gas. Neither galaxy angular momentum nor disc
rotation can be inferred from these ratios.

In 1776922 one component failed the archived-vector test. Repeating
the reference arithmetic order and computing a0 from the unrounded
scale brought the relative vector errors below 2.64e-14 at both widths.
The original component checks passed. The reference and reconstructed
force RMS also agree. Spatial convergence is still open.
