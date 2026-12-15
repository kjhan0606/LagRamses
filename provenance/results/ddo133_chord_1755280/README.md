# DDO 133 response to halo rotation at fixed final orientation

Grammar 1755280 used e37df26 and only archived model centroids.
For each geometry, smoothing width, boundary, age and beam, subtract
the rotating prediction from QUMOND and project this complex vector
onto the stationary minus rotating prediction. One real coefficient
is shared by all rings and both quadratures. Orthogonal residuals allow
any real coefficient. Segment distances restrict it to [0,1]. All amplitudes
are Euclidean distances divided by sqrt(6), in km/s. The local metric removes
a complex constant and log-radius slope separately for m=1 and m=3.

For the local joint metric, linear mixing improved on the closer endpoint
by at most 4.65 percent over 216 correlated cases. With natural weighting
the median minimum segment distances were 0.117 and 0.144 km/s at 60 and
120 Myr. In the raw third harmonic at 120 Myr the closest point was the
rotating endpoint in all 36 natural-weight cases. The unconstrained line
retained a median 80.2 percent of the rotating residual amplitude there.

This projection describes a direction in velocity space. Intermediate
pattern speeds can generate curved trajectories outside this segment,
and the coefficient is not a pattern speed. No observational noise model
or observed rotation curve enters. The experiment cannot establish
discrimination between cosmologies.

[Summary](summary.csv) · [Cases](cases.csv)
