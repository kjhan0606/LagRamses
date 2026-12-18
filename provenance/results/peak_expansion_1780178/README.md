# Cold expansion without gravity, cooling or a density gradient

Grammar 1780178 used the linked three-dimensional MUSCL/HLLC routine
for a one-dimensional velocity ramp u(x) = x with unit initial density
and internal energy density e = 1e-4. The central cell has zero velocity.
The test assigns centre samples to the conserved state. Exact volume
averages of the linear flow would include additional kinetic energy
dx²/24. The distinction matters when the gas is very cold.

At the right face the reconstructed central velocity is dx/2. For
sufficiently supersonic outward flow the central state supplies the
flux at both faces. The predictor gives density 1−dt/2 and pressure
(γ−1)e(1−γ dt/2). Momentum fluxes cancel by symmetry. The updated
energy density in the central cell is therefore

    e − dt [γ e (1−γ dt/2) + (dx²/8)(1−dt/2)].

All 25 checked minmod cases with dx ≥ 1/16 match this expression
to 1e-12. The last term can exceed the available thermal energy.
The continuum point value e/(1+dt)^γ stays positive.

| Cell width | dt | Minmod thermal energy density |
|---:|---:|---:|
| 1 | 0.02 | −2.37828e-3 |
| 1 | 0.00125 | −5.63605e-5 |
| 1/4 | 0.02 | −5.79653e-5 |
| 1/8 | 0.02 | 5.80503e-5 |
| 1/16 | 0.02 | 8.70543e-5 |

Each row is one update from the original state. The time intervals
end at different times. A single positive output cannot establish
convergence. This counterexample isolates a spatial reconstruction
effect independent of gravity. The full LCDM trajectory also has
velocity shear, density gradients, gravity and cooling. The test
does not determine which terms dominate there.
