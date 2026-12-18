# Initial gas flow at 54 preselected positions

Grammar 1773009 recovered all 54 seed-zero sites in their original order from
the Q branch of MUSIC 1772889. The independent selection used the Fourier
band and Gaussian window from [the force experiment](../peak_random_parent_1772856/README.md).
The flows use the full GRAFIC fields. Positive flow denotes convergence,
measured as minus the centred divergence of (1 + gas contrast) times peculiar
velocity in km/s per comoving Mpc. Multiplying by 1/a gives the instantaneous
continuity contribution to the contrast rate. This stencil does not reproduce
the Riemann solver. The smoothed measurement filters the divergence with a
periodic Gaussian of width one cell.

| Comparison | Opposite signs, raw | Spearman rho | Opposite signs, smoothed | Spearman rho |
|---|---:|---:|---:|---:|
| QUMOND inward force vs gas flow | 1 | 0.979 | 1 | 0.979 |
| LCDM inward force vs gas flow | 6 | 0.975 | 9 | 0.877 |
| Gas flow across models | 26 | 0.123 | 23 | 0.284 |

The force column uses the original band-limited, unsmoothed predictions.
These sites cluster within a single realization selected on Q-branch short
modes. The models share noise but differ in transfer functions, initial
velocities, matter content and background. A later contrast difference at
fixed coordinates cannot by itself isolate gravity. Job 1773015 waits for
1772926 and checks both saved epochs before evaluating changes. This record
contains no evolved density comparison or evidence for galaxy formation.
