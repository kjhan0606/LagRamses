# Gas contraction along one direction near the QUMOND density peak

At redshift 39 the gas near the peak selected in the QUMOND parent
expands in three dimensions at 0.253 times the Hubble rate. Its rms
extent decreases along some lines of sight. The minimum projected rate
is −0.129 in units of H. At the same comoving position in ΛCDM the
minimum is +0.940. The QUMOND minimum becomes positive when we double
the aperture radius. This sign change occurs outside the high-resolution
region of G451. We find no negative projected rate at the G451 site.

[PDF](rates.pdf) · [All six epochs](rates.csv) · [Source](plot.py)

![Projected gas expansion at both sites and the two latest common epochs](rates.png)

Each symbol shows the instantaneous fractional growth rate of the
three-dimensional rms radius. The endpoints span the minimum and maximum
over all directions of projection. They describe anisotropy. The shaded
region marks contraction and the dotted line marks expansion at H.
The horizontal scales differ between columns. Each column uses a fixed
centre and the same aperture radii in both models.
The axes that give the extrema can change.

## Measurements at the QUMOND-selected position

The entries are in units of each cosmology's Hubble rate. Radii are
comoving in Mpc/h. Values refer to the gas in each aperture at the
specified time.

| Redshift | Radius | Model | Minimum | Middle | Maximum | 3D |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 48.982 | 0.195 | QUMOND | +0.551 | +0.725 | +0.803 | +0.696 |
| 39 | 0.195 | QUMOND | −0.129 | +0.321 | +0.529 | +0.253 |
| 39 | 0.195 | ΛCDM | +0.940 | +1.010 | +1.047 | +0.999 |
| 39 | 0.391 | QUMOND | +0.358 | +0.612 | +0.726 | +0.570 |
| 39 | 0.781 | QUMOND | +0.670 | +0.789 | +0.842 | +0.768 |

The smaller aperture contains just 33 cell centres on the base grid.
The two larger apertures contain 257 and 2,109. Across the two sites,
two cosmologies, three radii and six epochs, only the first QUMOND
radius at redshift 39 has a negative minimum. Its two other generalized
eigenvalues are positive. This result identifies one compressive mode
of the instantaneous flow. We cannot infer that a bound object or a
rotating disc has formed. The overlapping apertures, sites selected
from different calculations and repeated outputs preclude treating
the 72 combinations as independent trials.

## Interpretation

The [measurement routine](../../tools/g451_expansion.py) uses the mass
and momentum on a 256³ grid in the 25 comoving Mpc/h box. Let **r** be
the proper displacement from the gas centre of mass and **u** the peculiar
velocity relative to the gas mean. For mass-weighted averages define
A = ⟨**r r**ᵀ⟩ and B = ⟨**r u**ᵀ + **u r**ᵀ⟩ / 2. The first term in
each growth rate includes Hubble expansion.

    D(n) = 1 + (nᵀ B n) / (H nᵀ A n)
    D    = 1 + tr(B) / (H tr(A))

The three projected rates follow from the generalized eigenvalues of
B with respect to H A, plus one. D is the growth rate of the rms radius.
It can be positive even when the minimum of D(n) is negative. Gas can
cross the aperture, so differences between snapshots need not measure
the evolution of the same gas elements.

The [G451 centre](../g451_region_history_1860287/) is the rounded
centroid of the 2,015 traced parent cells at (126, 126, 127).
The [second centre](../g451_sf_coverage_1884299/) at (190, 234, 38)
comes from a separate QUMOND calculation near redshift 49. Neither
centre follows a moving maximum. Both zooms resolve the second site
more coarsely than G451. Initial transfer functions, matter content
and expansion histories also differ. A difference between these
two models does not isolate a change of force law.

## Reproduction and next comparison

Run `python3 -IB plot.py` with Matplotlib and Python 3.10 or later.
The program reads only the four verified tables. We compared each
table byte for byte with its Grammar output. The script checks hashes,
coordinates, cell counts, common scale factors, the velocity
decomposition and the ordering of the rates. It compares duplicate
measurements at redshifts 58.832 and 48.982 before assembling the
[summary](checks.txt). The two records at each overlap use the same
snapshot. Agreement checks the extraction, without adding independent
evidence.

- [Initial fields and early outputs](../g451_expansion_1884603/)
- [Both models at redshift 58.832](../g451_pair_update_1899844/)
- [Both models at redshift 48.982](../g451_pair_update_1890162/)
- [Both models at redshift 39](../g451_pair_update_1923299/)

For redshift 29 use the same coordinates and all three radii. Check
the signs of the minimum, middle, maximum and D separately. The
[paired analysis](../g451_z29_transfer_1924292/) at revision
`2666abff7912249693b7edc988eb4acca9787401` writes these quantities
under `fixed_sites.expansion` for outputs before stars form. The
[volume analysis](../g451_qflow_1924594/) measures D and inward
peculiar gravity at two radii. It cannot supply the directional rates.
