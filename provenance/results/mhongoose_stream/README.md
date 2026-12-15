# Sensitivity of the frozen scores to azimuthal asymmetry

Use only the six [combined scores](../mhongoose_transfer_1752407/README.md)
for the infrared centre and both frames with successful mesh transfer.
Keep every weight and threshold fixed. The third galaxy failed coverage.
Test no new aperture. Use only mass maps, beam properties, and predicted
velocities. Retain the original selection outcome and all failures.

For the tangential and radial components of an m=1 perturbation use the
[NGC 1744 prescription](../../tools/ngc1744_lopsided.py) with the adopted
inclination of each galaxy. Define F(s) = R²/(R²+s²) at deprojected
angular radius R. Use F(32) − F(96), F(96) − F(160), and F(160) for
three smooth radial bands in arcseconds. In each component and band
the cosine and sine coefficients form a vector of norm at most A.
The bands are nonnegative and sum to F(32), so the amplitude of each
velocity component never exceeds A. A coherent alternative uses one
coefficient vector per component across all three bands.

Apply the original tracer weights, beam, and signed sums to the basis at
the emitters. Reproduce the smooth control to check the projection.
For a given band and component, a coefficient vector parallel or
antiparallel to the score response attains the maximum shift. Sum
the norms of the responses. For coherent phases sum the response
vectors across bands before taking norms. For every case divide the
signed distance to the threshold by the corresponding response.
Minimize over separate cases from both meshes and both sides of
the decision. No factor of two enters a test against a fixed cut.
Report the first threshold contact in km/s per component. The test
gives no estimate of the frequency of such motions in real galaxies.
