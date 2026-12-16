# Beam propagation of the velocity-blind opposing bend forecast

Grammar jobs 1764109 and 1764110 read the verified base and fine
force planes from jobs 1764066 and 1764067. They form idealized circular
flow at each disc position from the inward radial force, project that
flow to the sky, form intensity-weighted first moments with the
measured elliptical Gaussian beams, and deproject at the frozen
radii and angles. The model uses the same integrated natural-weighting
intensity as a common brightness proxy for both beam operators.
A uniform brightness control is also included. The beam analysis uses
the nominal photometric orientation and reads no velocity data.

The [comparison](comparison.csv) lists the nominal 75 degree opposing
wedges in the 12-sector partition at stellar mass-to-light ratio 0.5.
The fine DDO 99 model difference is -0.02365 before beam convolution
and -0.02083 or -0.02271 with the natural or robust beam, respectively,
in units of 10⁻¹⁰ m/s². The corresponding retained fractions are about
88 and 96 per cent. DDO 190 retains about 27 and 66 per cent in the
same wedges. The two galaxies have different nominal contrasts.
The statement refers to one fixed direction per galaxy, with all
rays in that aperture contributing at all three radii.

The complete per-wedge tables include cases with partial ray support.
The matched columns use the same rays before and after convolution.
The projection can amplify errors near the minor axis. The forecast
does not infer a real streaming field, unblur the input brightness,
simulate a spectral data cube, or account for noncircular motions.
No new simulation snapshots were written.

The first attempts encountered a concurrent solver interface change,
a precision mismatch between the weighted FFTs, and incomplete ray
support. The final jobs use the already verified force planes, evaluate
both FFTs in double precision, and record the common support.
