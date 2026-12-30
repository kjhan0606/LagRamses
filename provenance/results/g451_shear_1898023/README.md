# Angular momentum and shear in G451 before the first stars

The specific angular momentum of the tagged gas grew by a factor of 2.06 in ΛCDM and 118 in QUMOND between redshifts 99 and 58.83. The QUMOND gas started with a much smaller value. At the last shared output in this analysis it still had about 35 per cent of the ΛCDM value. The angle between the two angular momentum vectors changed from 94.6° to 72.7°. Both gas regions continued to expand in proper coordinates.

[Comparison figure](../g451_shearplot_1898095/angular.pdf) · [Directions and sensitivity](../g451_shearplot_1898095/angular.csv) · [Full velocity fits](fits.json) · [Snapshot list](snapshots.txt)

| Redshift | Model | Specific angular momentum (kpc km/s) | Angle to its initial direction | Velocity variance explained by the full linear fit | Additional variance from allowing rigid rotation |
| ---: | --- | ---: | ---: | ---: | ---: |
| 99.00 | ΛCDM | 5.300 | 0° | 57.06% | 0.000348% |
| 99.00 | QUMOND | 0.03273 | 0° | 98.45% | 1.23 × 10⁻⁹% |
| 84.47 | ΛCDM | 6.512 | 4.89° | 57.18% | 0.000399% |
| 84.47 | QUMOND | 0.4437 | 25.95° | 98.13% | 2.30 × 10⁻⁹% |
| 71.08 | ΛCDM | 8.277 | 8.56° | 57.15% | 0.000469% |
| 71.08 | QUMOND | 1.413 | 31.37° | 98.05% | 2.49 × 10⁻⁹% |
| 58.83 | ΛCDM | 10.901 | 11.07° | 57.00% | 0.000564% |
| 58.83 | QUMOND | 3.862 | 35.41° | 98.00% | 2.95 × 10⁻⁹% |
| 48.98 | QUMOND only | 8.975 | 38.04° | 97.97% | 8.98 × 10⁻⁹% |

At redshift 58.83, shear in the full fit accounts for 97.11 per cent of the projection along the measured angular momentum in ΛCDM. In QUMOND the projection is 100.002 per cent. The small rotational term in QUMOND points slightly against the measured vector. Requiring a tracer fraction of at least 99 per cent changes that sign and increases the extra variance explained by rotation in QUMOND from 2.95 × 10⁻⁹ to 2.45 × 10⁻⁷ per cent. This removes 2.89 per cent of its tagged mass. In ΛCDM the same cut removes 4.96 per cent of the mass and gives 0.000372 per cent extra variance. Both selections give less than 0.001 per cent in either model. The magnitude of the very small QUMOND signal depends strongly on selection.

These results concern a single velocity gradient across the original gas region. Local rotation and differential rotation need separate measurements. The [ring analysis](../g451_circulation_1895561/) also found no rotation-supported disc. There are no stellar particles at these epochs. Angular momentum of the full region cannot define a stellar rotation curve or an RAR point. The two cosmologies differ in their initial fields, expansion rates and matter content as well as their force laws.

## What the fit measures

Both zooms mark the same padded region at redshift 99. At each output we weight each leaf by the mass of gas it contains from that initial selection. We subtract the tracer centroid and mean peculiar velocity separately in each model. Neither the parent halo nor the smaller set of 2,015 initial cells has its own tracer. The measurements cover all the marked gas, including the buffer.

Write **r** for the proper displacement in kpc and **v** for the peculiar velocity in km/s. The code forms $C=\langle \mathbf r\mathbf r^\mathsf{T}\rangle$ and $M=\langle\mathbf v\mathbf r^\mathsf{T}\rangle$ with these mass weights. A cell of width $d$ contributes the covariance $d^2 I/12$ about its centre. Velocity is constant within each cell. The best linear velocity field has gradient $B=MC^{-1}$. Its antisymmetric part describes rigid rotation in this fit. Its symmetric part gives isotropic expansion and shear. Adding a uniform Hubble expansion changes neither the angular momentum nor the antisymmetric part.

We use two distinct comparisons.

* **Direction of angular momentum.** Project the angular momentum from each part of $B$ onto the measured vector $\mathbf j=\langle\mathbf r\times\mathbf v\rangle$, and divide by $|\mathbf j|^2$. The two projections sum to one. They can have opposite signs and exceed one in magnitude. The symmetric part can carry angular momentum when the shape and velocity gradient have different principal axes. A fit to the whole region cannot establish local vorticity.
* **Velocity variance.** Refit the entire field under the constraint that its gradient $S$ is symmetric. The optimum obeys $SC+CS=M+M^\mathsf{T}$. We report the reduction in the mass-weighted mean squared velocity residual when we allow all nine entries of $B$ to vary. We divide by $\langle|\mathbf v|^2\rangle$ and express the result as a percentage. This change in $R^2$ quantifies how much the extra rotational freedom improves the fit. The denominator includes motions that neither fit captures.

## Checks

The [estimator](../../tools/g451_shear.py) recovers analytical tests of shear, rigid rotation, isotropic expansion and bulk offsets. An independent least-squares fit on six symmetric basis matrices checks the reduction in squared residuals. The initial vectors reproduce the [original mask measurement](../zoom_tag_spin_1804538/). Every subsequent epoch reproduces the [mass, radius, bulk velocity and expansion rate](../g451_tracer_flow_1891897/) of the same tracer. The second sample includes only cells in which the tracer accounts for at least 99 per cent of the gas mass. The set of cells can change between outputs. Sampling each leaf at its centre gives another check on the spatial moments.

## Reproduction and follow-up

[Grammar job 1898023](slurm.psv) measured the initial grids and seven existing snapshots on one CPU. The [first plot](../g451_shearplot_1898084/) and the [plot with both samples](../g451_shearplot_1898095/) use the same table. The [queued measurements](queue.psv) at 13:19 KST on 30 December 2026 depend on paired kinematics at redshifts 48.98 and 39 and on the [Newtonian gas control](../g451_fixed_1891706/) at 84.47. Each analysis reads existing files. If stars or sink particles are recorded, the analysis reports that fact and stops fitting a gas-only history for that output. The Newtonian control uses the QUMOND initial gas and expansion history. Its result was pending at the time of this measurement.

Use `sha256sum --strict -c grammar.sha256` in each of the three archives. The input and parent digests refer to the original files on Grammar.
