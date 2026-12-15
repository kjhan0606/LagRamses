# Baryon-only CAMB failure at high wavenumber

Grammar 1757360 stopped before producing the first z = 99 zoom table.
Grammar 1757383 replayed the same coarse_fixed case from de85b4ee,
using an isolated CAMB 1.6.5 build with max_l_evolve = 512.
The [diagnostic patch](diagnostic.patch) only prints state on the
existing failure branch. The solver returned 1 as expected. The
diagnostic job completed because it recovered the error and the trace.

The [record](rows.txt) for transfer-only index 2936 has k = 632.029894
Mpc⁻¹ and conformal time 1.41347623 Mpc. DVERK propagated 117 components
out of a capacity of 565. Component 4, the baryon velocity variable
ix_vb, gave the largest weighted estimate. In this integration segment
DVERK accepted zero steps and rejected 17 consecutively. The attempted
step equalled the default minimum 7.5770154 × 10⁻⁷ Mpc, with estimated
error 5.89964 × 10⁻³ versus tolerance 1.83156 × 10⁻¹⁰. The minimum is
consistent with the default using unit weighted norm and this tolerance.

This is a numerical failure in the assumed GR seed calculation for a
phenomenological QUMOND run. The trace alone does not identify a
physical instability or establish accuracy at smaller k. The logged
mode lies above the level 12 corner, approximately 601 Mpc⁻¹. Check
modes on both sides of the corner and the tight-coupling transition
before adopting any integration change. No usable transfer table,
GRAFIC set or snapshot was produced.

[Columns](columns.txt) · [Replay](replay.log) · [Input checksums](parents.sha256)
