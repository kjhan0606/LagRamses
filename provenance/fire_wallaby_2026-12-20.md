# External halo comparison with FIRE-2 Core

We use the [FIRE-2 public release](https://flathub.flatironinstitute.org/fire)
and the [Core release notes](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/README.txt).
[Wetzel et al. (2023), Table 1](https://arxiv.org/pdf/2202.06969)
gives the approximate halo radii at 200 times the mean matter density,
host masses, stellar masses, dark matter mass resolution and softening.
The Core physics lacks AGN feedback. These external hydrodynamic zooms
cannot replace our paired calculations with AGN feedback. They offer
examples of profiles that have formed in ΛCDM. The selected hosts do
not sample a volume-limited population.

## Snapshot and units

[1795236](results/rar_fire_probe_1795236/) identified the five m11
Core hosts with a single snapshot file at z = 0 and the corresponding
tracking files. This file selection omits m11q. It does not use any
target velocities. Each job reads byte ranges of snapshot 600, checks
the server entity tag and file size and records the offsets and SHA-256
hashes. No particle snapshots are added to this repository.

For the primary host we used host.position[600,0] in comoving kpc.
We divided the particle coordinates and box length by h, applied the
minimum image convention and multiplied by the scale factor. Snapshot
masses in units of 10¹⁰ M☉/h give masses in M☉ after conversion. We
counted gas, high-resolution dark matter, low-resolution dark matter
and stars separately (types 0, 1, 2 and 4). Checks include the stellar
centroid in 2 kpc, particle masses, the total mass at the published
rounded radius and 90% of the stellar mass inside 20 kpc.

Jobs 1795243 and 1795246 stopped while parsing the quoted HTTP tag
and scalar snapshot index. Job 1795250 reconstructed m11i but failed
the 50 kpc contamination check. The first coarse particle is at
27.261 kpc. We preserved this failure and marked the shorter profile
as partial. We exclude every bin containing a coarse particle and all
larger radii. Our transfer is restricted to R ≤ 20 kpc and requires
every ring to lie inside the clean profile. A lack of low-resolution
particles inside the sphere does not remove tidal forces from outside.

## Conditional transfer

We take flag-0 DR1 candidates with the previous joint distance draws
and both photometric stellar mass proxies between 10⁸ and 10^9.5 M☉
at the median distance. We chose this range after inspecting the mass
catalogue. The only central candidate is J124433−021916. J123636+063715
and J124531−003203 are candidate satellites. For the satellites this is
a diagnostic with unstripped host profiles. It does not model infall.
The stellar masses are photometric aperture estimates and need not
equal the FIRE definition.

For each draw we convert all three angular radii at the same distance.
We add G M_DM(<R)/R² to the Newtonian acceleration of the WALLABY
baryons. The donor contributes no gas or stars. No length or mass
normalization of a simulated halo is fitted to a rotation curve.
We interpolate the cumulative mass in 10 pc bins and bound the speed
variation from the two enclosing bin edges. The spherical monopole
omits asphericity and exterior tides. The native table separately
lists the spherical acceleration of the simulated baryons and of
all simulated matter. It does not use the WALLABY baryons.

We use the [existing 4096 distance and NFW draws](results/rar_p2_wallaby_nfw_1769197/)
with the [updated gas profiles](results/rar_p2_map_transfer_1795190/)
in both models. For an optional mass check we keep only draws with
|log₁₀(M★,90 / M★,phot)| ≤ 0.3. This is a sensitivity window and
does not assign probabilities to the simulated haloes. The NFW
calculation already conditions on stellar mass and has no such cut.

For each coherent draw, raw1 is the largest absolute value of
V_model/V_Q − 1 across the three rings. The shape diagnostic
reports (max x − min x)/(max x + min x) for x = V_model/V_Q.
It removes a single multiplicative speed factor. Raw2 and shape2
omit the half-beam radius. The suffixes 16, 50 and 84 are percentiles
over the same distance draws for each donor. They do not describe
uncertainty in the population of haloes, the instrumental response
or observed velocities. The 5% count is descriptive.

## Verification at the primary site

[The first transfer](results/rar_fire_transfer_1795267/rings.csv) used m11i
and J124433−021916. Under the constant star formation rate prior, the
median difference between the logarithms of the donor and photometric
stellar masses is +0.057 dex. Under the formed mass prior it is +0.457 dex.
The respective counts within the optional mass window are 3868 and 428
of 4096. These are distance samples of a single galaxy. They are not
independent realizations of structure formation.

| Radius (beams) | Median R (kpc) | V_Q (km/s) | V_m11i (km/s) | Paired V_Q − V_m11i (km/s) |
| --- | ---: | ---: | ---: | ---: |
| 0.5 | 2.07 | 27.93 | 30.84 | −2.91 [−4.11, −1.55] |
| 1.5 | 6.21 | 66.29 | 60.30 | +6.00 [+4.90, +7.21] |
| 2.5 | 10.35 | 90.54 | 72.23 | +18.31 [+14.61, +22.35] |

These figures use the constant star formation rate prior and the full
distance distribution. Brackets give the 16th and 84th percentiles.
For this donor, 1,892,043 high-resolution dark matter particles lie
within the tabulated halo radius. The innermost aperture contains
as few as 1235 across the draws. The smallest inner radius exceeds
24 dark matter softening lengths. The largest speed range from mass
binning is 0.251 km/s or less. These checks cannot establish force
convergence in the galaxy. We have no repeat at higher mass resolution.
The convolved line profiles and pressure support are outside this test.
