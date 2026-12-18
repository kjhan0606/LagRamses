# DDO 154 fixed-source speeds and Iorio circular speeds

Grammar job 1778230 completed with exit 0:0 from source revision 4e234fe8. The job compared the already calculated 64 kpc, 1024³ periodic fields and their scalar algebraic estimates with the published Iorio et al. pressure-corrected circular speeds. It uses the same twelve angular rings from 60 to 390 arcsec, converted to radii at 4.04 Mpc; the original observed speeds are unchanged. The source table is the authors' published DDO 154 profile, archived here as `iorio.txt` with its input checksum. [Iorio et al.](https://arxiv.org/html/1611.03865) · [Authors' data download](https://www.filippofraternali.com/downloads)

The measured circular-speed uncertainties span 1.22–5.09 km/s. The pressure correction, V_c - V_rot, spans 0.56–2.30 km/s on the same rings. Comparing each fixed prediction to V_c without fitting any parameters gives the following unweighted descriptive RMS residuals:

| Gas scale height (kpc) | QUMOND (km/s) | Scalar estimate (km/s) |
| --- | ---: | ---: |
| 0.20 | 4.72 | 3.88 |
| 0.65 | 3.98 | 3.29 |

The two predictions differ by up to 3.84 and 2.36 km/s respectively. These differences and the pressure correction are both comparable in scale to individual quoted errors. The ring-level values are in `rings.csv` and the unrounded summaries are in `summary.json`.

The RMS values are not likelihoods, model selection statistics, or a detection. The predictions share the same gas mass model; its input and these kinematics use related observational data. Distance, inclination, stellar M/L, gas thickness, radial covariance and mass-model uncertainties have not been marginalized. The calculation does not compare with a Lambda CDM model and does not establish the independent-sample performance required for a discovery claim. The fixed axisymmetric source, periodic boundaries, and the absence of an external field are described in the [field comparison](../ddo154_algebraic_1778186/README.md).
