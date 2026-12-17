# Native 256 cubed Newtonian gas and FDM first steps in DDO 154

Grammar jobs 1767110_0 and 1767110_2 both completed. The 20 kpc periodic box has 78.125 pc cells. We use the same prescribed stellar density and gas column as the 128 cubed tests, with the original full-resolution periodic equilibrium candidates. The NFW halo and FDM envelope are fixed. The FDM wave evolves in the total gravitational field.

| Model | Interval (Myr) | Relative gas mass error | Initial force relative L2 error | Final-density reference relative L2 difference | Snapshot bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| NFW | 0.068395 | -1.11e-16 | 7.32e-13 | 8.73e-7 | 3585642944 |
| FDM | 0.025941 | -1.11e-16 | 7.33e-13 | 3.03e-7 | 3892429792 |

The FDM wave mass is conserved to relative error 2.22e-16. Gas density and internal energy stay positive. The initial force error is measured against an independent periodic discrete Poisson solve. No backups were written. The original snapshots and verified manifests remain in `/gpfs/kjhan/RAR_QUMOND/runs/ddo154_live_dark_1767110_{0,2}`.

The [QUMOND 256 cubed first step](../ddo154_live_snapshot_verify_1767091/README.md) also passed independent verification. All three models are therefore registered for the 256 cubed 20 Myr follow-up in Grammar array 1767114, which writes only one final snapshot per model. The full-resolution evolution tests numerical convergence of the gas-layer thickness and radial kinematics. They retain the same controlled adiabatic physics as the 128 cubed evolution.
