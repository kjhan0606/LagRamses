# Parent haloes and zoom particle budgets for the RAR targets

The existing 25 Mpc/h, 256³ dark-matter-only parent can supply mass-selected candidates for NGC 2403 and NGC 7793. Its 830 eligible haloes span 6.059 × 10¹⁰ to 1.752 × 10¹² M☉. The entire tested mass range of DDO 154 and DDO 52 falls below the catalogue floor. Group 434 was selected for NGC 2403. Its ICs describe a halo several times more massive than the photometric DDO 52 target. The DDO 52 fixed-source gravity test can proceed independently of finding its cosmological analogues. [Parent catalogue and input hashes](parent.json) · [DDO 52 fixed mass maps](../ddo52_disc_map_20261203/README.md)

| Galaxy and photometry | Nominal parent M₂₀₀c (10¹⁰ M☉) | Equivalent particles in 256³ parent | Expected finest CDM particles at level 12 (millions) | Parent haloes within the mass interval |
| --- | ---: | ---: | ---: | ---: |
| NGC 2403, Kroupa converted to Chabrier | 16.15 | 1,336 | 5.47 | 115 |
| NGC 7793, THINGS mass-to-light ratio | 12.04 | 996 | 4.08 | 127 |
| NGC 7793, PHANGS stellar mass | 14.77 | 1,222 | 5.00 | 109 |
| DDO 154, SPARC stellar luminosity | 2.14 | 177 | 0.73 | 0 |
| DDO 154, Zhang photometry | 1.42 | 117 | 0.48 | 0 |
| DDO 52, measured inner light plus outer exponential | 3.67 | 304 | 1.24 | 0 |
| DDO 52, S⁴G asymptotic photometry | 3.53 | 292 | 1.20 | 0 |
| DDO 52, Dale aperture | 4.60 | 380 | 1.56 | 0 |

We used the stellar masses already established from photometry and the project's redshift-zero central-galaxy and halo concentration relations. We varied the stellar mass offset at fixed halo mass by ±0.15 dex and the concentration by ±0.11 dex, with zero also included for each parameter. At fixed physical NFW profile we converted M₂₀₀c to the critical-density convention of the parent simulation. This step preserves the underlying population calibration. Each final column counts eligible parent haloes in that anchor's minimum-to-maximum converted mass interval. Different calibrations of one galaxy share a population. These ranges are sensitivity tests. They leave halo abundance, the dwarf stellar-to-halo relation and scatter beyond the tested values uncertain. [All 72 mass scenarios](photometric_mass_budget.csv) · [NGC 2403 calibration](../ngc2403_external_halo_1324385/README.md) · [NGC 7793 calibration](../ngc7793_photometric_halo_20261203/README.md) · [DDO 154 calibration](../ddo154_photometric_halo_20261203/README.md) · [DDO 52 photometry](../ddo52_stellar_source_20261203/README.md)

## Zoom candidates

The HOP input screen required at least 500 group particles and a member mass between 5 × 10¹⁰ and 2 × 10¹² M☉. We retain spherical masses with a measured overdensity crossing and at least 500 equivalent particles inside R₂₀₀c. We reproduce all twelve original NGC 2403 candidates in their original order and the same converted photometric reference mass. The original centring test rejected its second mass-ranked group, 295. For group 434, the expanded IC mask covers all 2,196 traced parent cells drawn from the three-radius selection. The original region's hydro initialization reached the first coarse step but applied a density floor to 4 level-11 and 262 level-12 leaves on the final initialization pass. Its bounded direct mass increase was at most 6.35 × 10⁵ M☉. The expanded region has passed its IC field audit. The corresponding hydrodynamic floor measurement requires initializing that region. Final counts inside the evolved R₂₀₀c, coarse contamination and the force errors in the inner disc remain unmeasured for group 434. [Original target selection](../lcdm_photometric_zoom_1578501/README.md) · [Expanded IC field audit](../lcdm_g434_enclosing_audit_1596320/README.md) · [AMR hydro initialization](../lcdm_g434_density_reader_1595548/README.md)

For NGC 7793, 34 distinct haloes lie in the intersection of the THINGS and PHANGS mass intervals. We rank them by the larger of the two absolute log-mass offsets from the nominal anchors. Group 460 has mass 1.331 × 10¹¹ M☉ and is within 0.0453 dex of both. Groups 464 and 503 follow. The THINGS and PHANGS mass rankings taken individually begin with groups 521 and 494. The joint shortlist assigns equal importance to the two extremes in log mass. The top twelve await particle tracing, centre and isolation checks. Identifying a similar mass does not establish a similar stellar disc, gas profile or feedback history. [Joint shortlist](shared_anchor_shortlist.csv) · [Individual rankings and nearby HOP groups](parent_shortlist.csv)

The existing Grammar trace job accepts `FULL_GIT_REVISION --ngc7793` to read the pinned joint shortlist, measure centre sensitivity in the existing parent snapshot and trace initial cell IDs for two and three R₂₀₀c. It requests two CPUs and 16 GiB for at most 30 minutes. Its two MUSIC point lists are produced from candidates passing the same centring and neighbour criteria as NGC 2403, if available. The job generates zero IC fields and zero RAMSES snapshots. The code has reproduced the preselected IDs against the parent catalogue, and Slurm accepted its resource request in a submission test. [Trace job](../../tools/lcdm_photometric_zoom.sbatch)

## Dwarf resolution

The parent DMO particle mass is 1.20873 × 10⁸ M☉. Assuming the evolved total mass stays at the adopted value and retains the cosmic dark matter fraction, a fully refined two-fluid zoom at level L contains approximately (M₂₀₀c / parent particle mass) × 8^(L−8) finest CDM particles inside R₂₀₀c. The dark fraction cancels between the enclosed mass and particle mass in this planning calculation. The level-12 CDM mass is about 24,891 M☉. One million finest particles at that level require a total-equivalent mass of 2.951 × 10¹⁰ M☉. [IC mass calibration](../lcdm_photometric_l12_inputs_1578517/README.md)

- **DDO 52.** Across three photometric anchors and all nine offsets per anchor, the expected level-12 count spans 1.033–1.810 million. At the low end, only 3.3% headroom separates the estimate from the target. A 512³ parent in the same volume would place about 2,017–3,535 DMO particles in these haloes at fixed mass.
- **DDO 154.** The corresponding level-12 estimates are 0.414–0.842 million. Level 13 would give 3.31–6.74 million under the same assumptions. A 512³ parent in this volume would place about 809–1,645 DMO particles in the target mass interval.

A higher-resolution parent and its halo catalogue would enable selection at the dwarf masses while keeping the existing catalogue thresholds. The particle numbers for a 512³ parent or a level-13 zoom are projections. Each evolved system still needs a count and contamination measurement inside its own R₂₀₀c and a force-convergence test at the observed radii. [Evolved particle inventory and force sampling](../lcdm_g434_multifluid_l12_1594575/README.md)

Run the catalogue screen from the LagRamses checkout with a new output directory.

~~~sh
python3 provenance/tools/rar_zoom_mass_selection.py \
  /gpfs/kjhan/RAR_QUMOND/analysis/lcdm_z0_so_m200_1271672 \
  /gpfs/kjhan/RAR_QUMOND/analysis/hop_lcdm_z0_1271118 "$OUT"
~~~
