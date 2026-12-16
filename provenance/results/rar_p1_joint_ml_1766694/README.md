# Stellar and halo sensitivity of NGC 7793 pilot bends

Grammar job 1766694 finished in 16 seconds with exit code 0. The job
used four requested CPU cores and no full snapshots or backups. The
[analysis](rar_p1_joint_stellar_nuisance.py) recomputed the Newtonian
and QUMOND fields for seven stellar mass-to-light ratios on each of
two periodic grids. The 64 kpc box, fixed 12 rings, gas distribution,
geometry, and nominal NFW halo follow the earlier pilot. The halo mass
anchor is inferred from the integrated prescribed stellar disc at
mass-to-light ratio 0.5. Changing the ratio does not automatically
change the anchor. The halo mass and concentration are instead
independent sensitivity parameters.

The local model uses Gaussian widths of 0.1 dex in the log stellar
mass-to-light ratio, half the earlier log halo-mass span, and 0.11 dex
in concentration offset. The widths are assumed sensitivity cases,
not measured joint priors. A shared-ratio case varies the baryonic
normalization together in QUMOND and NFW. A more flexible mathematical
case permits independent ratio shifts for the two model predictions.
The independent shifts have separate 0.1 dex penalties and do not
represent two physical stellar masses in the same galaxy. The local
prediction differences use finite derivatives around 0.5. Distance,
inclination, pressure support, disc thickness and real ring covariance
remain fixed. No observed residual or model-selection probability enters.

For the 512-cubed grid the numbers below are the squared bend distance
divided by the squared shape distance. The former uses the same six
prescribed pairs, and the latter removes a common offset. The
exponential example assumes a 1 kpc error-correlation length.

| Assumed ring errors | Fixed models | Halo only | Shared stellar ratio and halo | Separate ratios and halo |
| --- | ---: | ---: | ---: | ---: |
| Independent | 0.5303% | 0.5325% | 0.5348% | 0.5457% |
| Exponential | 3.1941% | 3.1829% | 3.1840% | 3.1992% |

For independent errors, the fixed shape and bend distances are 1.3776
and 0.1003. The separate-ratio case gives 1.3535 and 0.1000. For the
exponential covariance the corresponding fixed distances are 0.9048
and 0.1617, and the separate-ratio distances are 0.8981 and 0.1606.
The distances use a covariance propagated from the local responses.
The ratios are prediction-space measures and do not establish a
preference for either model. The 256-cubed results appear in
[results.json](results.json). Neither two grids nor a finite collection
of sensitivities establishes a general bound for other galaxies or
halo families.

The central fields reproduce the earlier archived fields at both grids
to relative tolerance 1e-8. Derivatives at 0.005 and 0.01 dex agree
to the stated tolerance. The maximum difference between the nonlinear
shared-ratio gap at plus or minus 0.1 dex and its tangent approximation
is 0.00193 dex per ring over both grids. The analysis independently
checks the effective-covariance distance against the corresponding
penalized linear fit for every statistic. Neither check establishes a
fully nonlinear joint marginalization or a calibrated physical prior.
All inputs and artifacts pass the attached checksum manifests.
