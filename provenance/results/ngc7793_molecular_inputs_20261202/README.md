# NGC 7793 molecular gas constraints for the fixed-source RAR comparison

The existing NGC 7793 LagRamses source combines stellar photometry and an H I profile. Two CO(2–1) measurements now constrain the omitted molecular component. The same molecular source should be included in both gravity models when its radial profile is available. [Existing NGC 7793 source and force tests](../../rar_galaxy_target_selection_2026-11-10.md)

| Measurement, expressed at the SPARC distance of 3.61 Mpc | Molecular mass including helium |
|---|---:|
| ALMA-LEGUS catalogue, 965 resolved clumps | \(9.01\times10^6 M_\odot\) |
| ALMA-LEGUS 12 m mosaic, integrated emission | \(1.33\times10^7 M_\odot\) |
| PHANGS 7 m + total-power map, integrated emission | \(1.13\times10^8 M_\odot\) |
| PHANGS with the published WISE3 aperture correction | \(1.51\times10^8 M_\odot\) |

Finn et al. used 12 m data from ALMA project `2015.1.00782.S` and fitted 965 clumps in a central \(180''\times114''\) mosaic. We obtained all rows of Table 8, matched their positions to the THINGS center and position angle \(290^\circ\), and rescaled their tabulated masses from 3.7 Mpc to 3.61 Mpc. At THINGS inclination \(50^\circ\), half the catalogued mass lies inside 1.074 kpc, and the outermost clump lies at 3.04 kpc. With SPARC inclination \(47^\circ\) at the same center and position angle, those radii are 1.041 and 2.92 kpc. The [half-kpc annular sums](summary.json) describe detections in this mosaic. Azimuthal coverage, diffuse flux, and sensitivity vary with location. [Finn et al. 2024, Section 5.1](https://doi.org/10.3847/1538-4357/ad1eec) · [VizieR Table 8](https://vizier.cfa.harvard.edu/viz-bin/w/VizieR-3?-source=J%2FApJ%2F964%2F12%2Ftable8)

Leroy et al. report \(\log_{10}L_{\rm CO(2-1)}=7.23\) in \(\mathrm{K\,km\,s^{-1}\,pc^2}\) for the 7 m + total-power PHANGS map at 3.62 Mpc and a separate aperture factor of 1.34. We applied the distance scaling and converted CO to gas mass with \(\alpha_{\rm CO(1-0)}=4.35\,M_\odot\,(\mathrm{K\,km\,s^{-1}\,pc^2})^{-1}\), including helium, and \(R_{21}=0.65\). The aperture-corrected estimate equals 13.2% of the helium-inclusive SPARC atomic mass and 3.24% of the SPARC stellar-plus-atomic mass at \(M_\star/L_{3.6}=0.5\). These ratios depend on the conversion and aperture correction. [Leroy et al. 2021, Tables 2–4 and Section 4.6](https://doi.org/10.3847/1538-4365/ac17f3) · [SPARC catalogue](https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt)

The PHANGS total gives a mass constraint for the fixed-source calculation. Its radial allocation still requires the 7 m + total-power moment map or a measured profile with coverage information. The inspected CANFAR public per-galaxy and moment-map listings did not contain an NGC 7793 entry. A rescaling of the detected clump profile to the PHANGS total would place the missing gas according to the footprint and sensitivity of the 12 m mosaic. No change to the current LagRamses source or force calculation was made on that basis.

The raw VizieR table is available in the source workspace at `data/alma_legus/ngc7793/finn2024_vizier_table8.tsv`. The [reproducible audit](audit.py) consumes it with `reports/ngc7793_things_audit_1267643/summary.json` and `data/sparc/SPARC_Lelli2016c.mrt`. The [results](summary.json) retain all three input hashes. Repeat runs produced identical output and the annular totals recover the catalogue count and mass at both inclinations.

## Published radial CO constraints

Lizée et al. Figure B.16(a) provides a radial CO(2–1) comparison based on PHANGS observations. We extracted 19 red observation bars from the PDF vector paths, using the linear radius and logarithmic intensity axes. The authors identify the continuous red curve as the median model. At the figure distance of 3.90 Mpc the last bar lies at 3.50 kpc, or 3.24 kpc at 3.61 Mpc. The last bar with both caps inside the plotting range lies at 1.30 kpc at 3.61 Mpc. The eleven outer bars reach the \(0.01\,\mathrm{K\,km\,s^{-1}}\) plotting floor. The last bar has a visible upper endpoint of \(0.094\,\mathrm{K\,km\,s^{-1}}\). The figure gives plotted error endpoints and the fitted curve. It leaves the numerical central intensities of the outer bars and the map coverage unresolved. We preserve the visible endpoints with the clipped lower endpoints flagged. All five outer rotation comparison rings lie beyond the final CO bar. [Lizée et al., Figures 1 and B.16 and Table 1](https://arxiv.org/pdf/2205.07365#page=43) · [Vector readback](co_profile_audit.json)

The separate ASTE CO(3–2) map spans \(5'\times5'\) with a \(25''\) beam. Muraoka et al. report that the central 1 kpc accounts for approximately 5.5% of the mapped CO(3–2) luminosity. The different transition samples different excitation conditions, so the CO(3–2) radial distribution cannot supply a CO(2–1) mass profile without a line-ratio model. The ALMA sSCALES programme lists NGC 7793 for combined 12 m, 7 m, and total-power CO mapping. [Muraoka et al., Section 3.1](https://arxiv.org/abs/1512.04159) · [ALMA sSCALES programme](https://almascience.nao.ac.jp/alma-data/lp/sscales)

## Conditional Newtonian force from a compact molecular disc

We assess the gravitational effect if all \(1.51\times10^8\,M_\odot\) in the aperture-corrected PHANGS estimate lies in an axisymmetric distribution at cylindrical radii \(s\leq3.5\) kpc. The 3.5 kpc support comfortably encloses the plotted bars at the common distance. The assumption supplies a controlled case for the unresolved radial allocation and carries no observational constraint on gas beyond 3.5 kpc.

At an exterior radius \(R>s\), the radial contribution of each mass element is inward. Moving a ring vertically away from the midplane reduces its radial force because the numerator \(R-s\cos\phi\) stays positive and the separation increases. For coplanar rings, the azimuth-averaged potential expands in powers of \((s/R)^{2n}\) with coefficients \([\binom{2n}{n}/4^n]^2\). Differentiating with respect to \(R\) gives a positive series for the inward force with each \(n>0\) term increasing with \(s\). The largest radial force per unit mass therefore comes from a thin ring at the support edge. Direct azimuth integration reproduced the elliptic-integral result at all five radii to within \(10^{-13}\) relative.

At \(R=4.20\) kpc, the compact mass can add at most \(402.3\,(\mathrm{km\,s^{-1}})^2\) to \(V_c^2\). With the M/L = 0.5 baryonic source and either fixed nominal photometric NFW halo, the corresponding speed increase is at most 2.25 km/s. The outer molecular force is inward as well, so the speed drop between 4.20 and 7.35 kpc can increase by no more than the inner speed increase. The corrected NFW drops are bounded by 4.28 and 3.36 km/s for the two nominal haloes, with the observed 31.0 and 22.2 km/s Hα and H I drops as the comparison. This bound applies to the direct Newtonian contribution with a fixed halo and the stated molecular mass and support. A QUMOND response requires recomputing the field, and gas at larger radii falls outside the compact-disc calculation. [Fixed-halo predictions](../ngc7793_photometric_halo_20261203/README.md) · [Numerical results](co_profile_audit.json)

Run the [audit](co_profile_audit.py) with the arXiv version of the Lizée et al. paper recorded in the report. The script recovers the plotted error bars and reads the existing molecular mass and Newtonian reference. It requires no field snapshots.

~~~sh
python provenance/results/ngc7793_molecular_inputs_20261202/co_profile_audit.py \
    /path/to/2205.07365.pdf NEW_SUMMARY.json
~~~
