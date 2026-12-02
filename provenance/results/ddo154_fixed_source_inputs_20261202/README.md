# DDO 154 axisymmetric LagRamses source

The two density tables give a fixed source for the Newtonian baryon-only diagnostic and the QUMOND field solve. They use a 64 kpc code length, density unit of 10⁻²⁴ g cm⁻³, and the file format accepted by the LagRamses `gravity_type=-5` source. The [source contract](source_contract.json) records the inputs and the four required exponential-height and gas-taper parameters. The [converter](../../tools/ddo154_prepare_fixed_source.py) regenerates the tables directly from the observational data.

## Stars

The stellar profile comes from the public SPARC `DDO154.dens` decomposition, with 82 radii from 0.01273 to 5.86341 kpc and zero bulge intensity. The public archive identifies this decomposition as uncorrected for inclination. Its radial integral, interpreted on circular disc radii, is 5.81 × 10⁷ solar luminosities at 3.6 μm. We normalize the profile shape by 0.9123 to the aperture luminosity of 5.30 × 10⁷ solar luminosities in the SPARC catalogue, 4.04 Mpc. This choice preserves the catalogue luminosity under the adopted axisymmetric geometry. The stellar normalization uses photometry alone. The original sky profile `DDO154.sfb` is preserved with the decomposition under `data/sparc/ddo154_photometry/`. [SPARC photometry and decompositions](https://astroweb.case.edu/SPARC/) · [SPARC catalogue](https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt)

At M/L = 0.5, the total stellar mass is 2.65 × 10⁷ solar masses. The stellar exponential scale height is 0.1045 kpc, from SPARC's relation for the catalogue scale length of 0.37 kpc. The density holds the first measured value to the centre and ends at the last tabulated radius. Comparing the resulting Newtonian stellar force with the published SPARC stellar contribution remains an independent check. [SPARC mass-model method](https://arxiv.org/html/1606.09251#S3.SS3)

## Atomic gas

The gas uses the intrinsic Iorio et al. profile, represented as the measured densities in midpoint annuli at 4.04 Mpc. The inner annulus extends to the centre and the last edge is 397.5 arcsec (7.786 kpc). LagRamses linearly interpolates its input tables, so each annular step is represented by two points 2 × 10⁻⁶ kpc apart. The conversion preserves the continuum annular mass to within a relative tolerance of 10⁻¹⁰. The final step goes to zero and defines this candidate's outer truncation. Its exponential height of 0.2 kpc is an assumed pilot value. [Iorio inputs](../ddo154_littlethings_inputs_20261202/README.md#published-tilted-ring-profile-from-iorio-et-al)

The truncated annuli contain 2.40 × 10⁸ solar masses of H I, or 3.19 × 10⁸ after the single helium factor of 1.33. Scaling Iorio et al.'s independently integrated total H I mass from 3.7 to 4.04 Mpc gives 2.99 × 10⁸ solar masses. The difference leaves the treatment of the emission outside the adopted annular model and the profile normalization as sources of uncertainty. The density here retains the published ring values. The [gas-force sensitivity comparison](../ddo154_hi_annuli_1595549/README.md) also includes the two moment maps and an exponential outer continuation.

The tables define a candidate radial mass source. They omit the detailed sky morphology and warp and have yet to be tested by the compiled LagRamses solver. The geometry and forces at the observed radii still need a grid and box-size comparison. A ΛCDM prediction also requires an independently constrained CDM halo.

## Compiled field comparison

The [Grammar runner](../../tools/ddo154_fixed_field.sbatch) uses the CPU FFTW build at LagRamses revision `632d466` and pins its executable checksum. The solver runs two static cases at 64 kpc on a uniform 256³ grid (0.25 kpc cells). Their effective namelists differ only by the QUMOND switch. Tabulated stars and gas supply the mass in both cases. A dilute static uniform gas enables the source deposition, and periodic FFTW removes its constant density mode. Cooling, star formation, enrichment, black-hole sinks, and radiation are inactive. The purpose is a first compiled field comparison of the fixed input, before testing the sensitivity to cell size and box size.

The [analysis](../../tools/ddo154_fixed_field.py) checks the compiled force arrays against the existing independent periodic discrete solver. It verifies the QUMOND source cell counts and samples midplane forces at 64 azimuths per radius. It reports Newtonian baryonic acceleration, QUMOND velocities and residuals at the ten selected SPARC radii and at the 23 published Iorio radii beyond 1 kpc. Each observation keeps its own reported speed and uncertainty at a distance of 4.04 Mpc for the physical radius.

The job requests four CPUs, 96 GiB, and one hour. It writes one HDF5 snapshot per case at the first step of a noncosmological run, with reported scale factor one. It uses `noutput=1`, `aout=1.1`, `tout=1.0d100`, `foutput=1`, and `fbackup=1000000000`. The estimate is 3.59 GB per snapshot based on the earlier 256³ disc run. The budget is 6 GiB each and the runner checks 64 GiB free before launch. Both effective namelist paths and the output policy are recorded in the job directory.

Local checks verified the exact namelist pair and the full force readback and rotation analysis on a synthetic HDF5 snapshot pair. The compiled DDO 154 run awaits submission.
