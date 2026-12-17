# Native live NFW and FDM gas first-step tests

Grammar tasks 1767047_0 and 1767047_2 completed with exit 0 in 12 and 18 seconds. The 128 cubed mesh is a conservative restriction of the [periodic halo density equilibria](../ddo154_hydrostatic_1767040/README.md). Both use the same observed smooth atomic-gas column and prescribed stellar source. The NFW and FDM envelope densities are added by gravity_type=-7. The FDM amplitude is coarsened at fixed wave mass in the constant-phase seed, read directly by the compiled solver and evolved for one synchronized interval. Negative squared rotation at the outer taper is set to zero velocity for this first-step diagnostic. The ambient floor and affected candidate mass are reported in each seed.json.

| Model | Elapsed physical time (Myr) | Relative gas mass error | Density L1 change | Native initial force relative L2 error |
| --- | ---: | ---: | ---: | ---: |
| NFW | 0.103068 | 0 | 2.8590e-4 | 3.2595e-14 |
| FDM | 0.098863 | 0 | 2.7083e-4 | 3.2574e-14 |

The FDM wave mass relative error is 4.44e-16. The stored gas density and internal energy are positive. The native force is compared to the independent seven-point periodic Poisson solve with the initial gas, star, halo and wave components. The alternative reference using the evolved densities gives relative force differences of 3.31e-6 and 2.69e-6, respectively. These data validate the first-step source and time integration, not the physical lifetime of the disc. The comparable [QUMOND gate](../ddo154_live_qumond_1766980/README.md) uses the same observed gas column and stellar profile.

The native runs preserve their sole first-step HDF5 snapshot and write no backups. Their original complete artifacts and input manifests are retained under /gpfs/kjhan/RAR_QUMOND/runs/ddo154_live_dark_1767047_{0,2}. Only compact diagnostic records are archived in Git. The next native array 1767065 evolves three fresh runs from the registered gas and wave initial conditions to a common 20 Myr endpoint.
