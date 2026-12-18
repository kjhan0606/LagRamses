# Newtonian acceleration from the gas that sourced the QUMOND field

Grammar 1778844 uses the step-eight gas density in each run. The
[compensated window](../peak_fixed_pc_1778776/) subtracts two normalized
spherical averages. Outside the larger radius the Newtonian field of a
mass element is harmonic throughout both balls, so the two averages
cancel. The periodic images also cancel and a uniform density has no
effect on this difference. This procedure cannot recover the absolute
Newtonian field needed for a local nonlinear boost.

Within the outer ball we treat each native cell as a mass at its centre.
The [kernel](../../tools/peak_force_kernel.py) is the difference of
enclosed window fractions divided by distance cubed. We check complete
leaf coverage, subtract a constant density and use the cosmological
Poisson coefficient 1.5 Ωm a. For a linear density profile the second
moment of the normalized weight is 3R²/11. The expected vector response
in cell coordinates is proportional to (Rout² − Rin²) ∇ρ / 22.
The L14 quadrature reproduces this coefficient to 9.46e-7 at 729 pc.

Let Dn and Dq denote the reconstructed Newtonian differences from the
Newtonian and QUMOND gas maps respectively. N and Q are the corresponding
saved fields after averaging onto the common mesh. Norms include all
343 sites. Angles are site medians.

| 729 pc | ‖Dn−N‖/‖N‖ | ‖Dq−Dn‖/‖Dn‖ | ‖Q‖/‖Dq‖ | Q to Dq |
|---|---:|---:|---:|---:|
| L13 | 0.06356% | 0.02617% | 6.84568 | 20.321° |
| L14 | 0.05960% | 0.02589% | 6.84612 | 20.333° |

The L14 angle with the independently evolved Newtonian control was
20.329°. The change in the Newtonian response to the gas map is smaller
than the discrepancy between reconstruction and saved Newtonian field.
The large angular difference persists, but these numbers cannot give a
precise causal fraction for gas evolution. The comparison includes
different discretizations of the averages. It tests a filtered vector
in a single early region, without a CDM halo or a rotating disc.
