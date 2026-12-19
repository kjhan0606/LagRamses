# Corrected baryon normalization for the four-way field comparison

Astra reviewed revision `951e2cc3` and found that its `rho_code - 1`
normalization used the code's total-matter density unit. For these
baryon-only inputs the actual GRAFIC header and namelist differ slightly:
the appropriate baryon contrast is `(Omega_m/Omega_b)*rho_code - 1`, with
factor `0.9999999757392073` in the pilot. This is a correction of about
2.43e-8, not a change of the dynamical simulation.

Revision `ebe9d108` applies that factor, records it, treats nearly constant
correlation inputs as undefined and clips only roundoff-size excursions
beyond [-1,1]. It also tests a nonzero common translation analytically and
corrects the description of the copied-state pilot null test.

Grammar 1782504 completed with verified artifacts. On the same pilot data the
density-response RMS changed by a factor 0.999999975738817; velocity and
acceleration response RMS values were unchanged. The copied-state interaction
remained exactly zero. This is a numerical regression, not a measurement of
the actual exchanged initial conditions or the full solver error.

The already submitted analysis 1782473 uses the old normalization and was
left intact. Corrected analysis 1782520 waits until 1782473 terminates and
both exchanged simulations succeed. The corrected version is the one to use
for baryon-contrast measurements; it reads existing snapshots only.
