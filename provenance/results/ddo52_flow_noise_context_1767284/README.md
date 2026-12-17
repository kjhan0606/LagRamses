# DDO 52 flow response in context of zero-flow mock scatter

Grammar job 1767284 compared the existing [single-seed radial-flow stress test](../ddo52_radial_flow_1767187) with the 36 previously scored zero-flow noise realizations of `../ddo52_natural_score_1765015`. All inputs and manifests were checksum-verified. The 36 zero-flow cases use common noise between the four model injections within each seed. The flow and no-flow development cases also share one noise realization, but that development seed is distinct from the 36 scored seeds. No observed velocities, new cubes, or new simulation snapshots were read or created.

The table uses the same pressure-corrected 36/72/108 arcsec log-acceleration bend reported in Paper I. The noise standard deviation is the sample standard deviation of the **paired model difference** across the 36 zero-flow noise seeds. The flow shifts are differences from the matched zero-flow development run at the same noise seed. They are divided by that descriptive scatter only to give a scale comparison.

| Quantity | Zero-flow paired-noise SD (dex) | Shift at -5 km/s (dex) | Shift at +5 km/s (dex) |
| --- | ---: | ---: | ---: |
| QUMOND minus NFW | 0.0361 | -0.0102 | -0.00288 |
| QUMOND minus local vector | 0.0275 | -0.0378 | -0.0161 |
| Smooth-force control bend | 0.0306 | +0.0116 | -0.00096 |

For the local-vector comparison, the two shifts are approximately -1.38 and -0.59 times the zero-flow paired-noise SD. The QUMOND–NFW shifts are -0.28 and -0.08 times the corresponding SD. The 5,000-resample seed-bootstrap percentile intervals for the three noise SDs are 0.0277–0.0428, 0.0212–0.0323, and 0.0227–0.0374 dex in table order.

These are not significance levels or false-positive probabilities. In particular, the 36 realizations contain no nonzero radial flow, and the response to each flow sign is measured at just one development seed. The paired model differences compare synthetic injections sharing the same noise and are not the observational error of one galaxy. The samples have already been examined and do not provide new independent validation. Additional flow realizations and realistic velocity fields would be needed to characterize the response distribution. Exact seeds, quantities, bootstrap settings, and assumptions are in `comparison.json` and `provenance/tools/ddo52_flow_noise_context.py`.
