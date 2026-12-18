# Sound-speed limit on the saved gas velocity field

Grammar 1777203 (QUMOND), 1777204 (Newtonian baryons) and 1777205
(LCDM) read the L8 parent snapshots at a = 0.020007157295234. Each
sphere is centred at the registered l_PP position. In the open sphere
of radius 32 cells, all 137059 central cells have complete stencils.

| Model | Gas mass above threshold | RMS jump before (km/s) | RMS jump after (km/s) |
|---|---:|---:|---:|
| QUMOND | 56.00% | 0.8052 | 0.6563 |
| Newtonian baryons | 0% | 0.0861 | 0.0861 |
| LCDM | 99.71% | 10.0725 | 1.5894 |

The jump is the Frobenius norm of the nine minmod velocity differences
across one cell. The RMS uses gas mass weights. Type 9 bounds this norm
by the local sound speed. It does not cap the bulk velocity. In QUMOND
the selected cells contribute 51.95% of the mass-weighted sum of squared
gravity magnitudes. The LCDM file is analysed for gas alone.

These numbers describe a hypothetical change of reconstruction on the
stored fields. The runs used HLLC with type 1. Type 9 currently requires
LLF. No gravity field was recomputed here. The Newtonian gas case uses
the QUMOND baryon initial conditions. LCDM uses a different cosmology
and perturbation amplitudes. No galaxy rotation or RAR is measured.
