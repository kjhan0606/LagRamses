# DDO 52 radial-flow stress test

The [prespecified exploratory plan](../ddo52_radial_flow_plan_20261217/README.md) reused the fixed development noise seed 521501 and the exact generator, source fields and fitting code of Grammar job 1764782. Jobs 1767165 and 1767166 added radial streaming with outer speeds -5 and +5 km/s. The streaming profile rises linearly from zero at the centre and reaches the specified magnitude at 36 arcsec. The unchanged azimuthal flow and gas distribution do not solve for a self-consistent response to the radial motion. The amplitudes are illustrative and are not measured DDO 52 inflow or outflow rates.

The four injections in each job use the same noise, beam, tracer, dispersion, viewing geometry, radial flow and fitting settings. The 3DBarolo fit holds the geometry fixed and varies rotation and dispersion, not radial speed. All 12 rings and pressure fits completed for QUMOND, NFW plus baryons, the local-vector control and the smooth-force control in all three flow conditions. Grammar job 1767187 verified source product manifests, the shared noise hash and unchanged input force bends. It then recorded the prespecified full-ring and opposing-sector comparisons.

The following values are pressure-corrected full-ring log-acceleration bends, or differences between bends, in dex at the fixed 36/72/108 arcsec rings. Negative values in the last two rows mean a more negative QUMOND bend.

| Quantity | 0 km/s | -5 km/s | +5 km/s |
| --- | ---: | ---: | ---: |
| QUMOND recovered | -0.10049 | -0.12520 | -0.11568 |
| NFW recovered | 0.01650 | 0.00200 | 0.00420 |
| Local vector recovered | -0.06454 | -0.05146 | -0.06364 |
| Smooth-force control recovered | 0.02179 | 0.03335 | 0.02083 |
| QUMOND minus NFW | -0.11699 | -0.12720 | -0.11988 |
| QUMOND minus local vector | -0.03595 | -0.07374 | -0.05204 |

The injected QUMOND-minus-NFW force contrast remains -0.05391 dex and the injected QUMOND-minus-local-vector contrast remains -0.01984 dex in all three cases. The mean response of the extraction pipeline is not inferred from one seed. In the negative-major-axis masked sector, the QUMOND-minus-local-vector contrast is +0.00524, -0.00104 and +0.01326 dex for 0, -5 and +5 km/s respectively. Those values are recorded as a sensitivity of the sector estimator, not as a significant detection of a sign change.

The result shows that the fixed reduction can respond to the specified radial flow even with the same source forces and shared noise. It cannot estimate a false-positive rate, general sensitivity to noncircular flows, or a distribution over galaxies. It does not simulate a warp, observed gas clumpiness, feedback-driven flows or the joint uncertainty in the real DDO 52 disc. The trial is developmental and does not revise the frozen classifier or unmask any independent target.

Each new job retained its four synthetic FITS cubes, fit outputs, logs and manifests, occupying 1,122,936,917 bytes and 1,122,936,839 bytes respectively under `/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_field_pair_1767165` and `...1767166`. No simulation snapshots or backups were created. The compact comparison and verified input hashes are archived here. The baseline is `../ddo52_field_pair_1764782`.
