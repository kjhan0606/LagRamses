# DDO 154 profile comparison on seven shared rings

Grammar 1749741 completed in 90 seconds using 45a1064 with --profiles.
The job verified inputs and outputs. The five unchanged numerical files
in results.sha256 are byte-identical to [1749719](../ddo154_force_grid_1749719/).
Only the new profile and small logs are copied here. [Profile](profile.json)
retains 12 speeds per gravity solution and the seven scoring indices.
[Summary](summary.csv) reports dimensionless distances, box and gas
height in kpc, and mesh cells per dimension. Each difference is fitted
NFW minus QUMOND. See [method](../../rar_zoom_equal_gbar.md).

At fixed circular-speed covariance, switching from measured rotation to
pressure-corrected circular speeds reverses the nominal free-scale ordering
only for the 0.65 kpc gas height with the Zhang anchor. QUMOND then has
the smaller distance on all four grids with both covariance choices.
The other three height and anchor combinations retain smaller nominal
NFW distances. Using CB1989 or uncorrected rotation speeds gives smaller
nominal NFW shape distances in every case.

On the corrected curve the fitted NFW minimum lies below QUMOND by
approximately 0.52 to 1.34 with diagonal errors and 0.27 to 0.85 with
exponential correlations. NFW has two fitted parameters in addition
to the common free normalization. These distances do not calibrate
significance or penalize flexibility. The cases share one galaxy.
Gas height modifies the force solution only. Neither the published
pressure correction nor deprojection was rederived at either height.
