# Radiative heating in the matched gas pair

The [adiabatic calculation](../paired_stream_fine_1762232/README.md) supplies two HLLC runs with monotonized central slopes on a 64 cubed base mesh and one fixed refined level. We repeat both laws with the native thermal operator and the Friedmann integral over each cooling interval. Both gases have the same baryonic density, velocity and expansion. The first set uses 68 steps of 0.02 and the second uses 136 steps of 0.01 in supercomoving time. The common endpoint is redshift 46.88733 after 8.246 Myr.

The first pilot, Grammar 1762349, preserved the density and time at initialization but increased T/μ from 33.90 to 38.35 K through the native cooling initializer. Its four gates therefore failed a matched-input check. Grammar 1762360 adds one fractional GRAFIC temperature field on each level to compensate for the initializer. Initial density is identical and the maximum change in initial pressure relative to the adiabatic control is 6.80 × 10⁻¹⁰. The four new gates all reproduced the initial state and matched the first few steps of the corresponding full runs.

At the nominal step the source supplies 8.8821 × 10⁻⁴ of the initial internal energy in supercomoving units, and at half step 8.8765 × 10⁻⁴. The source adds energy in all 19,775,488 and 39,550,976 cell updates per run, respectively. These counts refer to operations and include multiple updates of each leaf. The largest discrepancy between recorded thermal energy deposition and the internal energy change after the flux update is below 5.1 × 10⁻¹⁴ of initial internal energy per step. The source terms and endpoints are in the four full audit files. The tests start at approximately 34 K, with zero metals and without stars or sinks. The gas undergoes radiative heating in this regime.

Grammar job 1762375 averages the densities to 32 cells per side before taking the Fourier transform of the density contrast. Each difference between the two force laws is a complex vector. The numerator is either the change upon enabling the thermal operator at the nominal time step or the change upon halving the time step with the thermal operator active. The denominator is the norm of the adiabatic difference of the two force laws. The [response table](analysis/response.csv) records both operations for each force law and for the signed difference.

| Fourier band | Thermal operator shift divided by adiabatic gravity difference | Time step shift divided by adiabatic gravity difference |
| --- | --- | --- |
| 0 < j ≤ 7 | 1.42 × 10⁻⁷ | 1.65 × 10⁻⁵ |
| 7 < j ≤ 15 | 8.62 × 10⁻⁶ | 8.76 × 10⁻⁴ |
| 10 < j ≤ 15 | 1.45 × 10⁻⁵ | 1.48 × 10⁻³ |

The perturbations remain linear to good accuracy in this early low density interval. The small measured change does not establish a bound on radiative effects on a collapsing galaxy. The Newtonian contrast uses only the baryons. The simulation evidence concerns the thermal implementation and its numerical sensitivity. The run writes no full snapshots or backups.

Use archive.sha256 to verify the portable fields, tables and provenance files. The original manifests point to the raw run directories under /gpfs/kjhan/RAR_QUMOND. On a Grammar allocation invoke `bash rebuild.sh /absolute/path/to/new/output` to reproduce the response table from the portable fields.
