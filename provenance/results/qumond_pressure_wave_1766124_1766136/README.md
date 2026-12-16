# Direction-dependent growth of a weak adiabatic gas wave in QUMOND

Use a periodic, expanding baryon gas box starting at z = 99 with
fundamental density amplitude 10⁻⁵ and zero initial velocity. The
initial temperature perturbation is adiabatic. For QUMOND, the
imposed Newtonian field is 0.5 a0 and points parallel or transverse
to the wavevector. The Newtonian gas control uses the same density
and temperature. There are no radiative, stellar, AGN or particle
sources. The box length is 0.02503886 Mpc/h and the measured ratio
of pressure to Newtonian gravity coefficients is 1.600486. The
linear gravity gains are 1, 4/3 and 2. Integrate the linear density
equation with the tabulated expansion and compare to the native
Fourier mode at the same end time.

| Mesh | Newtonian fractional change | QUMOND parallel | QUMOND transverse |
|---:|---:|---:|---:|
| 16³ | −1.2913e-3 | −1.1702e-3 | −9.2614e-4 |
| 32³ | −4.5368e-4 | −3.3004e-4 | −8.2427e-5 |
| 64³ | −2.7174e-4 | −1.4771e-4 | +1.0041e-4 |
| Linear equation | −2.1927e-4 | −9.5099e-5 | +1.5325e-4 |

The table uses four steps of 0.25 code time. The two-step comparison
on 16³ and 32³ also finishes at the same epoch. The 64³ measured
transverse minus parallel contrast is +2.4812e-4, within 0.10% of
the linear value. The individual 64³ changes carry a nearly common
downward offset of about 5.3e-5. The coarser meshes erase the sign
of the transverse growth even though the orientation contrast
persists. This checks a weak wave in an imposed coherent field
and does not establish resolution of collapse in a zoom with a
self-consistent varying field.

Job 1766124 completed the native wave runs. Its initial
postprocessor assumed the phase-zero kick ledger preceded the
first transport step. Grammar 1766132 verified the immutable
outputs and read the early sound speed from thermal energy
after subtracting kinetic energy. Grammar 1766136 completed
the 64³ cases, using the measured 32³ pressure ratio as the
common reference with the same prescribed thermodynamics.
No job created a simulation snapshot or backup.
