# Where do the NGC 2403 rotation curves differ?

Grammar Slurm job 1607059 used 64 SPARC rings at 1.06–20.87 kpc and an adopted distance of 3.16 Mpc. Both field predictions use the same prescribed stellar and gas profiles. The Newtonian comparison adds a spherical NFW halo with parameters assigned from photometry and population relations. The run reads the archived field and halo tables. [Inputs and analysis design](../ngc2403_external_halo_1324385/README.md#joint-shape-comparison-on-the-64-sparc-rings)

## Model separation at two radial scales

The distance $D$ measures the difference between the two predicted log-acceleration profiles in units of the assumed shape errors. Each three-ring contrast removes a power law in radius. The 178 overlapping contrasts span 62 independent coordinates. The calculation includes the covariance between contrasts that share rings. The local tests give each interval a separate normalization and slope and combine the remaining shape information across intervals. A change in bin origin tests the effect of placing a feature near an edge.

| Radial intervals | Bin origin (kpc) | Independent coordinates | D at M/L = 0.5 | D at M/L = 0.7 |
| --- | ---: | ---: | ---: | ---: |
| Full curve | — | 62 | 5.793 | 3.732 |
| 2 kpc | 0 | 42 | 0.568 | 0.427 |
| 2 kpc | 1 | 44 | 0.589 | 0.270 |
| 4 kpc | 0 | 52 | 0.919 | 0.596 |
| 4 kpc | 2 | 52 | 0.873 | 0.709 |

The table assumes the nominal photometric halo and independent ring velocity errors. Most of the expected separation disappears once the trends within each interval are free. For the nominal halo, the local distance also stays below one for each of the two assumed correlated error models (correlation lengths 0.5 and 2 kpc). Across all nine halo choices, three covariance assumptions and four placements and widths of the intervals, the largest local distances are 1.63 and 1.01 at stellar M/L of 0.5 and 0.7, respectively. These sensitivity cases describe one galaxy. Removing the trends can also absorb part of a genuine feature.

## Comparison with the observed curve

With independent ring errors and the nominal halo, the full-curve shape residual gives χ² of 700.3 for QUMOND and 625.4 for baryons plus NFW at M/L = 0.5. At M/L = 0.7 the values are 597.7 and 625.3. The model closer to SPARC changes with the stellar mass, and all four values greatly exceed 62. The calculation conditions on the quoted velocity errors, the adopted baryonic profiles and the prescribed halo. Measured inter-ring covariance and uncertainties in disc geometry and the mass model would be needed to interpret the residuals as a gravity test.

## Sensitivity to periodic box size

The archived 64, 96, 128, 192 and 256 kpc boxes use the same baryonic source and 0.125 kpc cells. We recomputed the shape comparison with the baryonic acceleration from each box and held the nominal photometric halo fixed. At 256 kpc the recomputation reproduces the ten corresponding independent-error rows of Grammar job 1607059. [Input field tables](../ngc2403_fr02_boxes_20261118/README.md)

| Stellar M/L | Full-curve D at 64 kpc | Full-curve D at 256 kpc | Largest local D over all five boxes | Largest local change in the model difference from 192 to 256 kpc |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 4.218 | 5.793 | 0.946 | 0.0028 |
| 0.7 | 2.937 | 3.732 | 0.709 | 0.0027 |

The last column is the norm of the change in the signed model difference after projection and normalization by the assumed ring errors. The local rows use the same 2–4 kpc intervals and bin origins as above. All five boxes give local distances below one. The cell width stays fixed, so the comparison measures the box effect at the sampled resolution. [Numerical results and hashes](periodic_shape.json) · [Calculation](../../tools/ngc2403_joint_box_shape.py)

## Reproduction

The [CSV](joint_shape.csv) contains 720 distinct scenarios and radial selections, including individual unshifted bins and two further stellar M/L values. A separate check fitted an intercept and log-radius slope by generalized least squares on the original rings. The rank, model distance and both χ² values agreed for all 240 nominal-halo rows across all three covariance assumptions. The signed χ² differences agree with direct subtraction in all 720 rows.

Grammar ran [the submitted script](job.sbatch) at [the recorded revision](revision.txt) in 4 s on one CPU. The [Slurm record](slurm_accounting.txt) contains the exit codes and peak step memory. Run `sha256sum -c artifacts.sha256` in this directory to verify the archived table, script and revision.
