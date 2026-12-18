# Cooling intervals and energy at fixed supercomoving time

Grammar 1776303 used the same executable, gas fields and namelists as 1776262 and 1776282. The new runs integrate the square of the interpolated scale factor over each supercomoving interval. We checked the durations logged at all three levels against each accepted leaf update and integrated the Friedmann equations separately from the initial scale factor.

At 32 steps the accumulated duration exceeds the independent fixed-time solution by 42.27 ppm with endpoint sampling and 2.92 ppm with integration. The latter differs by −0.201% from the proper time between the recorded scale factors. These checks use different endpoints because the expansion table also approximates the relation between supercomoving time and scale factor.

The Newtonian internal energy shift from 16 to 32 steps falls from 7.92e-13 to 4.58e-13 in code units. The cosine between successive changes for 8, 16 and 32 steps goes from −0.833 to −0.559 in both gravity laws. The reversal persists. Over the same final refinement the relative change in their difference is 1.409% for either clock. Integrating the cooling interval alone does not resolve the individual thermal histories.

These fixed gas tests have no CDM or feedback. The FRW integral applies only to the cooling interval. The density, temperature conversion and radiation background still use the state at the end of each step.
