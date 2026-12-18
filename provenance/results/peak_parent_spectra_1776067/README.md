# Time sampling and long waves in the 100 Mpc/h parent

Grammar 1776067 compared the same initial fields at the matched final
epoch. The coarse and fine time integrations used 621 and 1242 steps
for QUMOND and 7 and 28 for LCDM. Spatial resolution is fixed at 256³.
The table gives the rms of the final gas density contrast difference
within each Fourier band divided by the rms of the coarser time solution.
Band limits are in units of the fundamental wavenumber and exclude the
upper endpoint. The last entry stops short of the axial Nyquist mode.

| Band | QUMOND | LCDM |
|---|---:|---:|
| 1–2 | 0.000165% | 0.194% |
| 4–8 | 0.000337% | 0.197% |
| 8–16 | 0.000540% | 0.215% |
| 32–48 | 0.00263% | 0.394% |
| 96–112 | 0.00825% | 1.128% |

In [the original test](../peak_parent_spectra_1776054/) a QUMOND
solve on long initial gas waves predicted gas changes at shorter
wavelengths in this box. For input wavenumbers below 4, the scores
at 4–8 and 8–16 remain 0.89475 and 0.94697 in the finer time run.
The complementary input gives −0.02893 and −0.01408. Applying the
same long-wave predictor to the finer LCDM run gives −0.03794 and
−0.01264. The two models have different initial transfer functions.
This comparison checks the time sampling of one realization. It
does not test changes of spatial resolution or cosmological volume.
