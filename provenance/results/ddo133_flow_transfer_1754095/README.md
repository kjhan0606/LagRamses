# Failure of third-harmonic classification across response prescriptions

Grammar 1754095 used the same pattern speed of 10 km/s/kpc, damping 0.5, tracer, geometry, halo assignments, full beams and paired noise placements in both calculations. We compared the twelve measured third-order coefficients to the nearest fixed noiseless template in Euclidean distance. The [simple library](../ddo133_beamline_1754065/README.md) contains circular rotation and the projected third harmonic from twofold forcing. The [expanded library](../ddo133_pressline_1754091/README.md) includes first-order streaming and the fourfold response with its third and fifth harmonics. It also includes alternative pressure and halo shapes. Each comparison uses two templates. No target velocities enter.

| Synthetic input | Template library | QUMOND recall | Halo recall | Balanced accuracy |
|---|---|---:|---:|---:|
| Expanded, spherical NFW | Simple | 100% | 100% | 100% |
| Expanded, spherical DC14 | Simple | 100% | 79.9–97.2% | 89.9–98.6% |
| Expanded, perturbed NFW or DC14 | Simple | 100% | 0–7.6% | 50–53.8% |
| Simple | Expanded | 0% | 100% | 50% |

Ranges span the two reductions and three support choices. In the reverse direction every simple signal fell closer to the halo template, even with spherical haloes and zero pressure. This control changes the streaming terms alone. When expanded mock spectra and templates matched, all placements recovered their input labels. Assigning identical inputs to both classes gave 50% balanced accuracy as required.

The perturbations were deliberately chosen to mimic QUMOND before spectral mixing. This tests whether misclassification is possible under the imposed limits. It gives no frequency for real haloes. The simple model also omits the oval, so the forward comparisons with perturbed haloes change multiple assumptions. The 144 placements overlap and reuse one galaxy. These tests do not determine which response is physically adequate. Independently constrained gas dynamics and a way to reject a poor fit to both templates are needed before interpreting a nearest-template label.

[Full directional scores and median distance margins](transfer.csv) · [Code](run.py)
