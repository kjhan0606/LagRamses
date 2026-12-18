# Particle and spatial sampling for the 100 Mpc/h pilot

Grammar 1775697 read the actual L13 headers, effective namelists and
[SPARC design masses](../peak_zoom_sparc_1775022/README.md).
The mean initial gas mass is 36,950 solar masses. Each finest CDM particle
in LCDM represents 199,130 solar masses. A million such particles require
1.9913e11 solar masses of high-resolution CDM inside the measured region.
This condition excludes coarser particles and does not apply to QUMOND.

The nominal stellar birth unit is 0.1 times the mean gas mass of the
finest IC level in both models. A single new particle may combine n units.
For a present stellar mass M and cumulative returned fraction f, estimate
the count as M / [(1−f) n × 3694.96 solar masses]. The calculation assumes
all corresponding stars stay in the galaxy. Only the stellar component
enters this estimate. Each extra IC level lowers the mass unit by eight
at fixed box size and m_star. Increasing the late AMR ceiling alone leaves
this mass scale unchanged.

| Design galaxy | L13 count at n=1, f=0 | First IC level for 1M, n=1 to 4, f=0 | Local level for 4 cells per radial interval |
|---|---:|---:|---:|
| NGC 2403 | 1,358,741 | 13–14 | 21 |
| NGC 7793 | 954,001 | 14 | 20 |
| DDO 154 | 7,171 | 16–17 | 19 |

These examples assume M/L = 0.5. The [table](sampling.tsv) varies M/L,
grouping and mass return independently. The last two columns give the
hydrogen density in cm⁻³ needed to supply one unit under the half-cell
mass cap, at z = 0 and X = 0.76. The separate density threshold of
1 cm⁻³ still applies. The table uses a geometric sampling criterion
for the shorter interval in a selected triplet. Measure force convergence
separately. A single initial displacement field at L13 cannot test these
higher mass resolutions.

The estimates use the mass prescription in patch/lagRamses at the revision
in revision.txt. To verify inputs.sha256, extract init_time.kjhan.f90 and
star_formation.kjhan.f90 from that directory at that revision. The headers
include the GRAFIC record markers. Check artifacts.sha256 locally.
