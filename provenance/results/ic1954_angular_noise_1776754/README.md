# Conditional velocity precision for IC 1954

Job 1776754 reads the frozen training margins and imaging geometry only.
In a circular toy disc, estimate inward acceleration from the squared
line-of-sight speed divided by radius and by sin²(i) cos²(theta).
Average the estimates on opposing rays before applying the frozen
weights. The variance of a known Gaussian error can be subtracted
from each squared speed. For a quadratic score with diagonal weights
b and true line-of-sight speeds u, define a = 2 b u elementwise.
With error covariance s²C, the score variance is
s² aᵀCa + 2 s⁴ bᵀ(C ∘ C)b. The second term uses elementwise squares.

We assume independent errors or correlations from the autocorrelation
of the recorded elliptical restoring beam. We do not model the blurring
of the signal. The third harmonic example chooses one phase with the
largest positive linear response across all radii and evaluates the
quadratic score change at that phase. It does not bound streaming.

At an assumed 120 km/s circular speed, the per-ray error needed for the
training gap to equal three score standard deviations is 0.525–0.608 km/s
at three radii and 0.580–0.644 km/s at five when removing ring means.
Removing quadrupoles as well gives 0.058–0.097 and 0.097–0.136 km/s.
These are illustrative noise scales. The score gaps come from model
maps, not measured velocities. Some single-ray accelerations in the
archive point outward. A circular conversion on those rays is invalid.
A prediction for a gas disc needs its dynamics, pressure and the
observing response. None of these numbers is an observed detection.
