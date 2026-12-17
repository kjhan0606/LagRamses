# Twenty Myr native gas response in DDO 154

Grammar array 1767065 completed all three tasks. Each model starts from its own pressure-supported periodic equilibrium with the same observed atomic gas surface density and fixed stellar source. The Newtonian models use a prescribed spherical halo or envelope, and the FDM model also evolves a complex wave with mass $10^{-22}$ eV/$c^2$. Gas evolves adiabatically on the 20 kpc, $128^3$ periodic grid (156.25 pc cells).

| Model | Endpoint (Myr) | Gas mass relative error | Density L1 change | Mean absolute height at R=2.350 kpc, initial -> final (kpc) | Final mean azimuthal speed (km/s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| NFW | 20.075 | 0 | 0.02486 | 0.3926 -> 0.3946 | 33.754 |
| QUMOND | 20.015 | 2.22e-16 | 0.07262 | 0.1614 -> 0.1757 | 29.139 |
| FDM | 20.098 | -1.11e-16 | 0.02473 | 0.3908 -> 0.3929 | 33.815 |

The wave mass is conserved to relative error 3.29e-14. Gas density and pressure remain positive in the stored states. The stored force agrees with the independently recomputed field on the final sources to relative L2 errors of 2.87e-6, 2.34e-5 and 4.45e-6 in NFW, QUMOND and FDM, respectively.

Across the 13 Iorio rings from 2.350 to 5.876 kpc, the final QUMOND mean absolute height is 0.374–0.445 of the NFW height, and the FDM height is 0.996–1.000 of the NFW height. The largest absolute annular mean radial speed is 0.151 km/s and the largest change in mean azimuthal speed is 0.129 km/s among the three models over these radii. The QUMOND gas expands vertically during the first 20 Myr. The thin initial layer spans roughly one cell in mean absolute height, so a mesh convergence test is needed. The models also start with different radial equilibria, and the radial force and velocity differences must be included in an observational comparison. These short tests do not establish the lifetime or formation of a realistic galaxy, and cooling, star formation and feedback are inactive.

Each source directory `/gpfs/kjhan/RAR_QUMOND/runs/ddo154_live_disc_response_1767065_{0,1,2}` retains the original single final snapshot and verified artifact manifest. The Git archive contains the radial tables, numerical verification and provenance without the large snapshots.
