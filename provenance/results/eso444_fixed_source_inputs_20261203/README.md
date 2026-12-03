# ESO 444-G084 fixed stellar and gas inputs

These profiles place the SPARC stellar light and the detected MHONGOOSE H I on the same 4.60 Mpc distance scale. The converter writes the radial surface-density tables and scale heights used by LagRamses `gravity_type=-5`. Each variant can supply the same mass distribution to both gravity solves. The files describe a centered axisymmetric stellar disc and atomic gas with helium. The warp and molecular gas remain separate modelling uncertainties. [MHONGOOSE profiles](../eso444_mhongoose_hi_20261203/README.md) · [Input converter](../../tools/eso444_prepare_fixed_source.py)

## Photometry and stellar mass

The public SPARC decomposition has 30 disc points and zero bulge contribution. We rescale the original 4.83 Mpc radii by 4.60/4.83 and the catalogue luminosity by the square of that ratio. At 4.60 Mpc the catalogue luminosity is 6.44 × 10⁷ solar luminosities. The released decomposition is uncorrected for inclination. We interpret it on circular radii and multiply the raw integrated light by 0.797 to match the catalogue luminosity. The table reaches 4.04 kpc. About 17% of the circularized light integral lies outside 63.90″, the last radius with `kill=1` in the original surface photometry. Both extracted photometric files are preserved under `data/sparc/eso444-g084_photometry/`. [SPARC source files](https://astroweb.case.edu/SPARC/) · [SPARC photometry and mass modelling](https://arxiv.org/html/1606.09251#S3.SS1)

Applying M/L = 0.5 at 3.6 μm gives a stellar mass of 3.22 × 10⁷ solar masses. The WISE-based MHONGOOSE estimate is 4.90 × 10⁶ solar masses at the same distance. We assign that lower total mass to the same Spitzer profile shape as a sensitivity case. The ratio of the two normalizations is 6.57. The profile uses an exponential vertical scale height of 0.116 kpc from the SPARC scale-length prescription. [MHONGOOSE Table 1](https://vtechworks.lib.vt.edu/server/api/core/bitstreams/ad20bde8-aa8f-4b47-bad4-cd0e14180946/content#page=5) · [SPARC scale-height prescription](https://arxiv.org/html/1606.09251#S3.SS3)

## Matched input variants

| Input | Stellar mass (10⁷ solar masses) | Atomic gas plus helium (10⁸ solar masses) |
| --- | ---: | ---: |
| [Reference](reference/source_contract.json), coarser map and Namumba geometry | 3.220 | 1.4093 |
| [WISE stellar mass](wise_stellar_mass/source_contract.json) | 0.490 | 1.4093 |
| [Finer beam](finer_beam/source_contract.json) | 3.220 | 1.3384 |
| [Alternate geometry](alternate_geometry/source_contract.json), coarser map and Veronese geometry | 3.220 | 1.4093 |

The reference uses the coarser map for its larger detected area near the outer feature radius and the Namumba mean geometry for consistency with the public circular-speed curve. The gas has an assumed exponential height of 0.20 kpc. The source converter multiplies hydrogen by 1.33 once, validates the interpolation against the annular masses, and truncates at the last annular edge of 7.36 kpc. The sole negative annulus in the reference adds 231 solar masses of hydrogen when its mean is set to zero. The signed flux within all positive annuli is retained.

The code-unit tables integrate to their recorded continuum masses, and the rendered Newtonian and QUMOND namelists differ only by the MOND switch. In a 64 kpc box, sampling the surface-density tables at the centers of a 256³ mesh biases the integrated stellar mass by +1.42% and the integrated gas mass by +1.20% to +1.40%. At 512³ the corresponding biases are +0.11% and +0.34% to +0.43%. These are mass-sampling checks. They leave the force convergence and the observed outer circular speed at 4.23 kpc to be verified.

Reproduce the reference from the repository root using the extracted SPARC files and the archived MeerKAT annular table.

```sh
python provenance/tools/eso444_prepare_fixed_source.py \
    /path/to/ESO444-G084.dens /path/to/SPARC_Lelli2016c.mrt \
    provenance/results/eso444_mhongoose_hi_20261203/annuli.csv NEW_OUTPUT
```

Use `--stellar-normalization wise`, `--configuration r00_t00`, or `--geometry Veronese2026` to reproduce each sensitivity input. Each source contract records the hashes of the three inputs. The companion raw SPARC photometry file `ESO444-G084.sfb` has SHA-256 `db98ee62765555211845776569eb2b74c000517904019833ce9a71a7d985ed29`.
