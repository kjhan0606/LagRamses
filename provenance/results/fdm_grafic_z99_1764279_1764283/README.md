# Native lagCAMB FDM force replay at redshift 99

Grammar 1764263 generated the density and velocity transfers from lagCAMB
`ae654008bbd09a6c15c4218eb3f178e57008d980`. The native CPU replays used a
periodic \(32^3\) gas and wave mesh with an axion mass of
\(10^{-22}\,\mathrm{eV}\). The replays used the verified executable from
1764160. Each run wrote two HDF5 snapshots of 7,679,936 bytes each and
wrote zero backups. The original snapshots and complete run trees are
under `/gpfs/kjhan/RAR_QUMOND/runs/fdm_grafic_phase_JOBID`.

Grammar 1764259 stopped during staging because the transfer output
omitted the two individual velocity fields. The revised transfers
loaded in 1764264. The integration completed one step and the verifier
rejected the run because the initial output was missing. The trigger in
revision `94027931` lies just below the starting scale factor so the
first output occurs before integration.

Grammar 1764279 verified the interpolated density and velocity inputs.
The first force agreed with the independent discrete Poisson
calculation to a relative L2 error of \(8.96\times10^{-11}\). The gas and
wave used the same elapsed interval. The absolute L2 discrepancy of the
complex wave after one interval was \(3.54\times10^{-16}\), and the
relative wave mass change was \(5.11\times10^{-15}\).

Grammar 1764282 and 1764283 held the velocities and executable fixed
and supplied synchronous and coordinate-count densities, respectively.
The table gives the predicted absolute norm of the vector force shift
and the absolute bound defined before the comparison. All values use the
code force units.

| Fourier mode | Predicted shift | Numerical bound | Status |
| --- | ---: | ---: | --- |
| (1, 0, 0) | 2.94 × 10⁻⁷ | 4.19 × 10⁻⁸ | Resolved |
| (0, 0, 8) | 1.14 × 10⁻⁸ | 1.04 × 10⁻⁷ | Unresolved |
| (2, −3, 6) | 1.44 × 10⁻⁸ | 1.01 × 10⁻⁷ | Unresolved |

The runs verify the reader and first force for the supplied linear
perturbations. The density convention for nonlinear evolution and the
convergence of resolved FDM galaxy rotation curves remain open.
