# Superseded calculation

Do not use the image correction from this job. It omitted one
projection factor in the denominator of the velocity fit. The
cross-validation in job 1798508 stopped on empty view subsets.
The corrected calculation at 2a3265bc uses squared projection
weights and checks the fitted response against direct sums.
Use job 1798509 for all results. These files document the failure
and let the new analysis verify that the other methods were unchanged.
