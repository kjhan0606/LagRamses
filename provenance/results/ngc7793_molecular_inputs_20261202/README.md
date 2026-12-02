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
