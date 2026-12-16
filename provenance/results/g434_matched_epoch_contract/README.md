# Group 434 comparison at the same scale factor

The matched outputs are the ΛCDM output 00001 of job 1764815 and the
QUMOND output 00002 of job 1764313. Their snapshot info files give
scale factors 0.0101527461384042 and 0.0101527461384041, respectively.
The QUMOND job 1764616 extends the evolution from the second output
and is separate from the matched comparison. The archive records
the [QUMOND effective namelist](../qumond_g434_adaptive_1764143_1764313/1764313/effective.nml)
and the [ΛCDM effective namelist](lcdm_effective.nml).

| Condition | ΛCDM | QUMOND |
| --- | --- | --- |
| Matter and background | CDM and baryons, Ωm = 0.315 | Baryons only, Ωm = 0.04930 |
| Initial state | Fresh GRAFIC run | Continuation of the baryon-only GRAFIC history |
| Hydrodynamic solver and Courant factor | HLLC, 0.8 | HLLC, 0.4 |
| Pressure fix | Enabled | Disabled |
| AMR candidate selection | Registered birth-field criterion and mass criterion | Gas mass thresholds |
| Level subcycling | Fine-step ratio 2 | One step per coarse step at every active level |
| Sinks and AGN | Sinks disabled | Native sink/AGN configuration enabled, zero sinks at the output |

The jobs set the original cooling method, Haardt–Madau option and
reionization redshift 8.5. Both use channel-resolved stellar
enrichment settings and exclude dust and ray tracing. The verified
QUMOND output contains zero stars and zero sinks. Configured stellar
and AGN channels do not establish active feedback.

For the adopted matter plus Λ backgrounds, the proper time from
\(a=0.01\) to the matched output is 0.39656 Myr in ΛCDM and
1.00238 Myr in QUMOND. These values follow from
\[
t(a)=\frac{2}{3H_0\sqrt{\Omega_\Lambda}}
        \operatorname{asinh}\left(\sqrt{\frac{\Omega_\Lambda}{\Omega_m}}
        a^{3/2}\right),
\]
using a flat background and no radiation component, as in the
comparison backgrounds. The code time printed in the snapshot
header is not the elapsed proper time. The physical mass
conversion uses each snapshot's own density unit. The ΛCDM
density unit is about 6.389 times the QUMOND unit, while the
length and velocity units agree to tabulated precision.

The density and thermal comparisons therefore characterize two
different early cosmological histories at the same redshift. A
gravity-only attribution would require common initial baryon
fields, background, AMR evolution policy, and hydrodynamical
controls as applicable. A galaxy-scale comparison requires later
outputs with resolved discs and verified stellar and AGN activity.
