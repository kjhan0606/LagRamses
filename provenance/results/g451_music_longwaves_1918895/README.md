# G451 baryon density and velocity modes at redshift 99

Grammar 1918895 tested the [short-wave cutoff](../g451_long_wave_control_1918915/)
on a periodic 256³ grid. With the cutoff disabled, the four GRAFIC
fields agree byte for byte with the original generator. With it enabled,
the relative complex L2 error over all allowed modes is at most
4.70 × 10⁻¹⁰. The boundary at eight fundamental wave numbers corresponds
to a wavelength of 3.125 comoving Mpc/h. Only the six axial modes lie
exactly on that sphere. The plane sums in [full](full/) and [long](long/)
measure them before conversion to single precision.

| Field | Relative boundary error before conversion | After conversion | Fraction of original short-wave power left |
| --- | ---: | ---: | ---: |
| Density contrast | 1.27 × 10⁻¹¹ | 4.20 × 10⁻⁵ | 2.66 × 10⁻⁷ |
| Velocity x | 1.89 × 10⁻¹⁰ | 1.23 × 10⁻⁴ | 1.85 × 10⁻⁵ |
| Velocity y | 3.55 × 10⁻¹⁰ | 3.52 × 10⁻⁴ | 2.25 × 10⁻⁵ |
| Velocity z | 1.98 × 10⁻¹⁰ | 3.26 × 10⁻⁴ | 5.15 × 10⁻⁵ |

All fields pass the native boundary tolerance of 2 × 10⁻⁶. The
[comparison](comparison.json) also records the larger rounding errors
in the files that a simulation would read. The [nested-grid analysis](../g451_q_ic_contrast_1918948/)
must check the realized perturbations before any claim about collapse.
The [temporary fields](temporary_cleanup.tsv) from this job were removed.
The executable, axis measurements and logs remain on Grammar.
The input, parent and artifact manifests passed there. Run
`sha256sum --strict --ignore-missing -c artifacts.sha256` for the archived subset.
