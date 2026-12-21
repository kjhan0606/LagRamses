# Tagged gas in the q_PP control zoom at the first hydrodynamic step

Grammar job 1801833 read the initial conditions and logs of the completed ΛCDM and QUMOND control runs in the 100 Mpc/h box. At redshift 99 the finest mask selected 30,114,000 level-14 cells in each model. We integrated the input baryon density over the selected cells, using the model's background baryon fraction and the GRAFIC density floor. No selected cell reached the floor in either run.

| Model | Mass from initial cells | Mass from lagRamses | Fractional difference |
|---|---:|---:|---:|
| ΛCDM | 1.084214915982e-6 | 1.084214897884e-6 | −1.6692e-8 |
| QUMOND | 6.850723414093e-6 | 6.850723580297e-6 | +2.4261e-8 |

Masses are fractions of the total background matter mass in each model's box. We evaluated the first available gas inventory, before the AGN update in ΛCDM and before stellar mass return in QUMOND. The corresponding scale factors were 0.01000000 and 0.01000947. QUMOND had zero collisionless dark matter. The test checks the integrated mass of the selected gas. Galaxy membership, resolved circular speeds, and the RAR require evolved galaxies.

Job 1801836 applies the calculation to G451 after both first steps. Jobs 1801837 and 1801838 include the same measurement in the G470 ΛCDM and QUMOND first steps. The G470 jobs use the 25 Mpc/h inputs from job 1801820. Both request zero snapshots and backups.
