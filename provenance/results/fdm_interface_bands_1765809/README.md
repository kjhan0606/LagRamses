# Initial and evolved FDM force differences at shared long wavelengths

Grammar 1765809 used the six existing [interface snapshots](../fdm_amr_interface_1765791/).
The analysis first reconstructs the periodic force and then retains modes
within an integer Fourier radius of 8 or 16. The ratios below use the
RMS field of the second arm as the denominator in the fine interface
zone. Changes subtract each arm's own initial force.

| Common Fourier radius | AMR HJM–wave vs all-wave initial | AMR HJM–wave vs all-wave change | All-wave AMR vs uniform initial | All-wave AMR vs uniform change |
| --- | ---: | ---: | ---: | ---: |
| 8 | 5.93e-15 | 0.2925 | 0.00853 | 2.4505 |
| 16 | 7.63e-15 | 0.2893 | 0.00803 | 3.1628 |

The AMR representations start with the same coarse long-wavelength force
to numerical precision, but subsequently differ at the shared modes.
The HJM–wave versus all-wave difference of about 29 per cent therefore
survives removal of shorter-wavelength modes, compared with 30 per cent
without a cut. This compares two numerical representations on the same
AMR patch, without isolating boundary flux from differences in transport
within each representation. The separate comparison with the uniform
run already has an initial force mismatch. Its ratios normalize to a
small four-step force change and do not measure the fractional error
in the total force. [Output and region metrics](bands.json).
