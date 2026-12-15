# Local shear under adaptive refinement in the Group 480 zoom

Grammar 1760631 at a9949ead compares [two L11 runs](../g480_threshold_1759618/README.md) with a shared initial realization and identical expansion clocks. Each began with the same forces. The [analysis](../../tools/g480_local_shear.py) uses all 12 subsequent samples. For each L9 lattice cell it measures the symmetric trace-free linear variation in the eight L10 mean accelerations using the [octet decomposition](../g480_octets_1760612/README.md). This samples a finer scale than the L8 parent gradients reported previously.

For a region and epoch, divide the norm of the threshold-four minus threshold-eight tensors by the threshold-eight norm. Stack all tensor entries over all octets before taking norms. Flag an octet if either history reports any coarser visit or fallback stencil in any of its eight blocks. The last column of [history.csv](history.csv) recomputes the ratio on the unflagged subset only. The subset can change with time. Neither subset isolates the causal effect of a single stencil because gravity is nonlocal and the trajectories may diverge.

The paired analysis 1760632 depends on L12 series 1759575. Its masks also include both bracketing L12 samples. It projects the paired shear difference onto the initial L12 minus L11 difference using one fitted coefficient per region and epoch. The residual measures departure from that initial pattern. Time interpolation, mesh adaptation and nonlinear evolution can all contribute. Only exact clock matches avoid interpolation. These quantities use the initial mass lattice before collapse and cannot establish convergence of the final galaxy quadrupole.

## Threshold sensitivity

| Region | Step | Relative shear RMS | Flagged octets | Share of squared difference | Unflagged RMS |
|---|---:|---:|---:|---:|---:|
| Virial intersection | 1 | 2.7934% | 576 / 9360 | 94.05% | 0.6991% |
| Virial intersection | 12 | 2.1784% | 559 / 9360 | 93.18% | 0.5824% |
| Inner union | 1 | 0.1337% | 0 / 384 | 0% | 0.1337% |
| Inner union | 12 | 0.0593% | 0 / 384 | 0% | 0.0593% |

At a = 0.02704831 the virial difference is concentrated in about 6% of the octets. The inner union has weak sensitivity at both endpoints. The initial L11 versus L12 difference precedes these adaptive changes and requires separate interpretation.

Verify retained files with `sha256sum -c artifacts.sha256`. Parent hashes refer to the run directories and the original staged labels.
