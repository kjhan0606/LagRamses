# Stellar particle resolution in the baryon-only QUMOND zoom

For a galaxy with stellar mass $M_\star$, one million stellar particles require a mean present particle mass at most $M_\star/10^6$ in the chosen aperture. In a baryon-only QUMOND snapshot the stellar particles supply the physical particle count. Gas is represented on the mesh. Zero-mass PIC placeholders and BH sink-cloud records are excluded from the count.

The SPARC sample table gives total 3.6 µm luminosities. Applying the two mass-to-light ratios used in the fixed-source sensitivity study gives the following planning limits. The table uses the entire galaxy luminosity. An aperture containing a smaller fraction of the stellar mass requires a correspondingly smaller mean particle mass for the same count. [SPARC sample table](https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt)

| Galaxy | 3.6 µm luminosity ($10^9 L_\odot$) | Mean stellar particle mass limit at $M/L=0.5$ ($M_\odot$) | Limit at $M/L=0.7$ ($M_\odot$) |
| --- | ---: | ---: | ---: |
| NGC 2403 | 10.041 | 5,021 | 7,029 |
| NGC 7793 | 7.050 | 3,525 | 4,935 |
| NGC 2976 | 3.371 | 1,686 | 2,360 |
| DDO 154 | 0.053 | 26.5 | 37.1 |

In a 25 Mpc/h box with the project baryon abundance, a mean-density gas cell contains about 4,621 solar masses at IC level 12 and 578 solar masses at level 13. These values follow from the initial comoving cell volume and the mean baryon density. They characterize gas resolution in the ICs. The stellar mass recorded at birth follows the star-formation and feedback settings. DDO 154 remains a prescribed-source observational pilot. A million stellar particles at the DDO 154 mass scale would require a much smaller stellar particle mass than an NGC 2403 analog. [Group 434's ΛCDM IC resolution](../lcdm_g434_multifluid_l12_1594575/README.md)

The cuRamses star-formation path in lagRamses sets the event mass to $m_{\rm star}\,m_{\rm sph}$ when the namelist parameter `m_star` is nonnegative. With a negative value it uses the hydrogen density threshold and the finest mesh volume with the cosmological density and volume conversions. The Poisson draw can combine multiple events in a single particle, assigning birth mass $n$ times the event mass. Feedback later changes the current stellar mass. The observed planning limits apply to the mean present mass of the population. Verify the stellar particle masses, aperture counts, and force convergence in the evolved galaxy. [Star-formation implementation](../../../patch/cuRamses/star_formation.kjhan.f90) · [Cosmological units](../../../amr/units.f90)

## Aperture measurements

The [HDF5 audit](../../tools/rar_particle_aperture.py) accepts a center in unit-box coordinates and an aperture radius in physical kpc at the output epoch. It uses the minimum-image distance and reads the particle arrays in chunks. It counts positive-mass stars and CDM separately, records zero-mass and sink-cloud populations, and converts code mass using the snapshot background and the solver's constants. It reports mean present stellar mass, mean recorded birth mass when available, and the mass-weighted effective number $(\sum m)^2/\sum m^2$. Whole-box mode supplies a diagnostic inventory. For the eventual galaxy comparison, choose and record the aperture from the resolved galaxy or halo consistently across models.

The audit does not classify CDM particles by their initial refinement
level or establish the origin of stars. Earlier versions could report a
pass for the million-particle target from the total count, including
coarse particles. The audit now reports that numerical threshold
separately and leaves high-resolution qualification unknown when the
total reaches the target. A total below the target rules out a qualifying
subset. The archived example counts below are unchanged, and none has a
positive aperture pass. For CDM zooms, the separate
[halo particle census](../../tools/lcdm_zoom_halo_particles.py) uses the
IC mass classes. That census requires an IC reader to qualify the
million-particle target, checks the conserved mass spectrum and the
snapshot matter and baryon densities, and leaves qualification unknown
when no reader is supplied. The calling workflow must verify the reader
files and their provenance. QUMOND stellar origin and gas resolution also
require independent validation. Neither particle count replaces a force
convergence test at the measured radii.

The archived HLLC artificial source tests exercise the audit on lagRamses outputs with stars, gas, and a sink. The [control inventories](control_counts.json) record the adopted sphere, files, and hashes. The hashes match the two original job manifests. The sphere is centered at (0.5, 0.5, 0.5) in the periodic box and has a radius of 100 physical kpc. The center and radius are software test inputs.

| Run and selection | Physical stars | Physical CDM |
| --- | ---: | ---: |
| QUMOND 1269213, whole box | 1,071,158 | 0 |
| QUMOND 1269213, test sphere | 16 | 0 |
| ΛCDM 1269214, whole box | 676,819 | 32,768 |
| ΛCDM 1269214, test sphere | 16 | 9 |

The QUMOND whole-box mean recorded birth mass is about $9.66\times10^5 M_\odot$. The corresponding mean current mass is about $7.43\times10^5 M_\odot$. The audit excludes 32,768 zero-mass placeholders and 2,109 sink-cloud records from the QUMOND box count. A synthetic periodic boundary case also verified the minimum-image selection and the exclusion of zero-mass and sink-cloud records.
