# Initial and evolved correlations between the two parent boxes

Grammar 1791026 measured the normalized real Fourier inner product r
for the gas density contrast and for minus the divergence of peculiar
velocity. The ratio is the baryon-only RMS divided by the ΛCDM gas RMS.
At z = 99 the baryon-only branch uses a GR seed. At z = 48.982 it uses
either a linear GR continuation or the actual QUMOND hydro run. Each
comparison uses the corresponding ΛCDM field at the same epoch.

| Field | k in h/Mpc | Seed ratio | Hydro ratio | Seed r | Linear GR r at 48.982 | Hydro r at 48.982 |
|---|---|---:|---:|---:|---:|---:|
| Density | 0.063–0.251 | 0.1080 | 0.3216 | 0.4969 | 0.4969 | 0.5184 |
| Density | 0.251–0.503 | 0.0064 | 0.0575 | −0.2155 | −0.2125 | −0.0742 |
| Convergence | 0.063–0.251 | 0.0330 | 0.3489 | 0.4974 | 0.4965 | 0.5220 |
| Convergence | 0.251–0.503 | 0.0020 | 0.0864 | −0.2105 | −0.2100 | −0.0537 |

Exact cuts in [coherence.csv](coherence.csv) use the integer Fourier
radius |n|, with 1 ≤ |n| < 4 and 4 ≤ |n| < 8 in the 100 Mpc/h box.
The longer wavelengths show substantial relative growth and little
change in the normalized correlation. In the next band the correlation
moves toward zero. A shared white noise realization does not guarantee
similar gas maps. The signed transfer amplitudes weight the modes
differently and opposite signs reverse some modes. A band average
is not an estimate of random phase scatter at a single wavenumber.

Seed rows reconstruct both input fields with the archived noise and
signed interpolation, and check the RMS against the measured GRAFIC
conversion errors. Base and fine rows repeat both GR calculations
at [two accuracy settings](../peak_linear_epochs_1790915/).
Hydro rows use the measured Q, L and L−Q norms from the
[pair analysis](../peak_parent_gravity_gap_1791000/), independently
of its dummy Newtonian column. They use r = (Q² + L² − ‖L−Q‖²)/(2QL),
where Q and L in scalar products denote the two RMS amplitudes.
All inner products count conjugate modes. The small baryon-only
signal at high k has [large numerical uncertainties](../peak_linear_compare_1790932/).
This is one realization. The correlation cannot determine causation
or predict the RAR of a formed disc.
