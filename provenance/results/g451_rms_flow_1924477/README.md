# Does gas contract on subkiloparsec scales at redshift 39?

Gas in the original G451 region gains mass in ΛCDM. A gain in a
comoving volume can occur during physical expansion. We tested for
contraction using the gas velocities at a fixed epoch in two ways.

## Growth of the rms radius

[Grammar job 1924477](joint.psv) repeated the [fixed aperture calculation](../g451_volume_flow_1924463/)
and measured the rate about the gas centre of mass. Both simulations
cover 8,226,318 common sites. We used all gas in each sphere and
centred the sphere on the same level-12 cell in both simulations.
The [coverage rule](../g451_local_gas_1924435/) requires full sampling
over 11 cells along each axis. The analysis includes no density cut.
Spheres overlap and do not constitute independent galaxies.

Let **r** denote the proper displacement of each gas element from the
gas centre of mass inside the sphere. With peculiar velocities measured
relative to the mass weighted mean, the instantaneous growth rate of
the rms radius in units of H is

$$
\mathcal D=1+\frac{\sum_i m_i \mathbf r_i\cdot\mathbf u_i}
                         {H\sum_i m_i|\mathbf r_i|^2}.
$$

Subtracting the centroid leaves the numerator unchanged. For total gas
mass M and centroid displacement **b** from the grid point, the second
moment in the denominator decreases by $M|\mathbf b|^2$.
[Direct sums](flow.json) agree with the moment calculation to within
1.6 × 10⁻¹⁵ at the tested positions. Moving the origin changed the
expansion rates by up to 0.00602 in ΛCDM. No aperture changed sign.

| Proper radius at redshift 39 | Minimum D in ΛCDM | Minimum D in QUMOND |
| --- | ---: | ---: |
| 0.452 kpc | 0.26627 | 1.00979 |
| 0.904 kpc | 0.40665 | 1.00979 |

In ΛCDM the gas expanded more slowly than the background at both radii
at 4,447,434 centres (54.06 per cent). In QUMOND the gas expanded faster
than the background at both radii everywhere sampled. Rates are relative
to each background. In physical units H differs between the two runs.
Neither model showed a decreasing rms radius. Of the 1,864 [ΛCDM peak
positions](matched.json.gz), 1,620 showed slower expansion at both radii
in ΛCDM. The QUMOND gas expanded faster than the background at all
1,864 positions. The two cosmologies already differ in the initial
conditions. The comparison does not isolate the force law.

## Principal axes

[Job 1919561](deformation/submission.txt) compared the same accepted
outputs using the [earlier spatial mask](../g451_deformation_1919552/).
The analysis requires 2,014 parent cells and complete centred differences
at three offsets. The resulting sample has 6,729,464 common centres.
The eigenvalues of the symmetric proper velocity gradient give the
principal rates. Their sum measures the fractional volume growth rate.

| Offset in cells | ΛCDM centres with one negative rate | Minimum principal rate / H, ΛCDM | Minimum trace / H, ΛCDM | Minimum principal rate / H, QUMOND |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 38 | −0.2150 | 0.3838 | 0.9894 |
| 2 | 0 | 0.0263 | 1.0350 | 0.9894 |
| 4 | 0 | 0.1983 | 1.3117 | 0.9894 |

The [trace](deformation/rates.json) stayed positive everywhere in both
models. Contraction along one axis in ΛCDM depends on the difference
spacing. The result alone cannot establish collapse or a rotating disc.
The stencil calculation uses the nominal comoving box length. The
apertures use the snapshot length conversion. The cell widths are
0.226526 and 0.226109 proper kpc, respectively. The larger spacing would
bring the aperture rates closer to unity and preserve the sign of each
rate and the sign of each difference from H.

## Reproduction

Run `sha256sum --strict -c bundle.sha256` and `python3 -IsB verify.py`
in the archive. The [checks](verified.txt) cover the published counts,
units, derivative intervals and the independent [peak measurements](../g451_local_gas_1924435/measured/).
The original directories under `/gpfs/kjhan/RAR_QUMOND/analysis` are
`g451_rms_flow_1924477` and `g451_strain_1919561`. The input, parent
and output digests passed verification there. Each job read existing
snapshots. [Job 1924489](submit-29.txt) will repeat the aperture analysis
after the redshift 29 [peak search](../g451_local_gas_1924435/).
