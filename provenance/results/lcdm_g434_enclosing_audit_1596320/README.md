# Group 434 expanded-region initial-condition audit

Grammar job `1596320` completed in 54 seconds with exit code `0:0`, using two CPUs and a 16 GiB allocation on `grammar022`. It read the existing fields from MUSIC job `1596136` using revision `30fe7a18f413e60fea1614763798745e92852145`. The outer job's original strict white-noise hash failure is preserved. The follow-up verified the source checksums before and after the audit. It generated zero IC fields and zero RAMSES snapshots. [Accounting](slurm_accounting.txt) · [Output policy](output_policy.txt) · [Input checksums](source_fields.sha256) · [Archived result checksums](selected_artifacts.sha256)

## Trace coverage and registered phases

All 2,196 traced base cells have their full set of 4,096 level-12 children marked, or 8,994,816 marked cells within the trace. The masked total on the full level-12 rectangle is 54,186,424 cells, compared with 43,848,568 in the point-trace ICs. The registered level-8 white noise has an RMS difference of \(1.03\times10^{-17}\) and a maximum difference of \(2.78\times10^{-17}\) from the archived Group 434 reference, within the \(1.78\times10^{-15}\) tolerance. The phase comparison applies to level 8, and the mask coverage describes the initial region. It does not measure the final halo's particle count or contamination. [Coverage and roundoff comparison](enclosing_audit.json) · [Previous Group 434 ICs](../lcdm_g434_multifluid_l12_1594575/README.md)

## Gas and dark-matter field checks

All density, velocity, displacement and refinement records in the five level arrays passed the geometry and finite-value checks. The numbers below use the same-level GRAFIC mask. The velocity comparison subtracts components at matching array indices, before particle displacements and AMR interpolation.

| Level | Marked GRAFIC cells | Marked cells with \(\delta_b\leq-1\) | Baryon speed RMS (km/s) | CDM speed RMS (km/s) | Relative speed RMS (km/s) |
|---:|---:|---:|---:|---:|---:|
| 8 | 15,116 | 0 | 17.780 | 18.036 | 0.256 |
| 9 | 112,271 | 0 | 17.880 | 18.138 | 0.257 |
| 10 | 863,779 | 0 | 17.928 | 18.187 | 0.259 |
| 11 | 6,773,303 | 1 | 17.949 | 18.208 | 0.260 |
| 12 | 54,186,424 | 34 | 17.951 | 18.210 | 0.263 |

At level 12 the minimum marked contrast is −1.3945. The full rectangle has 120 cells with \(\delta_b\leq-1\). The 34 marked cells are about 0.63 per million of the input mask, compared with 33 of 43,848,568 marked cells in the prior ICs. RAMSES can refine outside this input mask and apply its density floor to positive subthreshold values. The prepared reader will measure the actual density correction and hierarchy under the same settings used for the point-trace ICs. [Full array and masked statistics](geometry_audit.json) · [Prior scalar audit](../lcdm_g434_ic_scalars_1595547/README.md) · [Reader settings](../lcdm_g434_density_reader_1595548/README.md#no-output-reader-for-the-expanded-region)

## Parent-grid coherence and power

After undoing the periodic zoom shift, the gas density has correlation 0.999793 with the uniform parent, with an RMS difference of 2.034% of the parent's RMS. The point-trace ICs gave 0.999822 and 1.887%, respectively. The six baryonic and CDM velocity-component correlations remain above 0.99993. [Parent-grid comparison](analysis/summary.json)

In the highest audited shell, \(12.06\)–\(16.08\,h\,\mathrm{Mpc}^{-1}\), the ratios of measured power to the MUSIC input are 1.0018 for gas density, 0.9454 for CDM density, and about 0.9485 for both velocity fields. The ratios differ from those of the point-trace ICs by less than \(10^{-4}\) in this shell. This power deficit persists after the geometry change and is already present on the parent grid. The comparison spans the reported shells and leaves the full level-12 spectrum and evolved force convergence open. [CAMB and MUSIC shell comparison](analysis/camb/summary.json) · [Previous shell comparison](../lcdm_g434_multifluid_l12_1594575/camb_summary.json)
