# Does the input spectrum predict the contrast between adjacent gas cells?

Grammar 1779649 compared the L14 transfer tables with the
[measured block variances](../peak_seed_blocks_1779646/) at z = 99.
Both use the signed baryon density transfer (column 2, counting from zero).
In the single-fluid GR seed for QUMOND it equals the total density transfer.
The [uniform replay](../peak_parent_music_1772889/) separately checked
the choice of column against the generated parent fields.

| Parent side (pc) | Predicted Q/L rms | Measured Q/L rms | Q measured/predicted | LCDM measured/predicted |
|---:|---:|---:|---:|---:|
| 181 | 7.724e−6 | 4.968e−6 | 0.681 | 1.058 |
| 362 | 1.471e−5 | 9.996e−6 | 0.679 | 0.999 |
| 725 | 3.169e−5 | 2.147e−5 | 0.676 | 0.999 |
| 1450 | 6.961e−5 | 4.673e−5 | 0.672 | 1.001 |

For a homogeneous field, the expected squared difference between a
child mean and its parent, averaged over the eight children, equals
the child variance minus the parent variance. We sum the difference
of squared discrete cube windows over periodic modes through radius
96 in Fourier index. Above that radius we integrate to the axial
Nyquist wavenumber using the isotropic mean of the squared window.
Each cell pair at distance r contributes sinc(kr) with sinc(x) = sin(x)/x.
Halving the transition radius changes scaled moments by at most
4.08e−7. Halving the integration grid changes them by at most 5.05e−9.

The input spectra predict weak small-scale structure before QUMOND
acts. The Q rms is systematically lower in this patch than the
unconditional prediction. The model uses complete cubes and an
ensemble of phases. It omits partial boundary blocks, zoom filters
and selection of a particular peak. The four scales share long modes.
This comparison cannot identify a normalization error or certify a
relativistic MOND seed. A phase-matched reconstruction can test how
much of the offset follows from the particular long waves in this box.
