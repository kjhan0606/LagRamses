# A gas-only test of gravity in the G451 zoom

Two runs start at redshift 99 with identical gas, expansion and hydrodynamics. Both use a baryon density parameter of 0.0493017, a vacuum density parameter of 0.9506983 and the same composite solver executable. The only change to the effective namelist is `use_mond`. The Newtonian branch lacks sequential sink insertion. Neither solution contains stars, sinks or particles. This comparison isolates the early gas response for the chosen background. The ΛCDM run has live cold dark matter and a separate expansion history.

Grammar job 1891724 ran on 16 ranks for 21,127 seconds. It wrote one 10,839,950,448-byte checkpoint and no backups. The [preparation](../g451_fixed_1891706/README.md), [source](../../tools/g451_fixed_gas.py), [output policy](policy.json) and [file checksums](checkpoint.sha256) identify the experiment. The two runs share 321 force evaluation times through the saved state at step 160, redshift 84.47098. We exclude the next update. Each mesh then has 48,444,026 leaves.

## How much has the gas changed?

The [measurements](comparison.json) give a correlation of 0.995775 between the two density contrasts after volume averaging onto the common 256³ grid. Their rms amplitudes are 2.977 × 10⁻⁴ for QUMOND and 1.879 × 10⁻⁴ for Newtonian gravity. Strong correlation can coexist with different growth rates. The ratio of box rms accelerations, 46.42, includes coherent accelerations and says little on its own about the internal motions of a forming galaxy.

The [same comoving region](../g451_translation_1898963/README.md) loses gas in both runs. Its fractional mass change differs by a factor of 4.26. For the [originally tagged gas](../g451_moments_1892430/README.md), the rms peculiar speed after subtracting the mass-weighted mean velocity is 0.13558 versus 0.01707 km/s. [Velocity gradients](../g451_shear_1898089/README.md) show that most of this motion comes from shear and expansion. The [principal rates](../g451_strain_1892999/README.md) remain positive across the sampled region. These measurements cannot establish a rotation curve or a radial acceleration relation.
