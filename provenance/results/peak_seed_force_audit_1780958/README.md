# Independent integration of the initial baryon force

Grammar 1780958 used ea413242. Jobs 1780954 and 1780955 stopped on
the new reader's header order and a weight array collision respectively.
Neither produced a measurement. The final reader verified the original
two density hashes from [1779165](../peak_initial_force_1779165/).
It maps Fortran records directly and sums opposite cell pairs. Five
Gauss points integrate the radial polynomial of degree eight. We use
the code Mpc and nominal cosmological parameters for the acceleration
conversion and the same comparison epoch a = 0.01007596192292711.

Both columns below divide the rms Newtonian gas acceleration for the
baryon-only seed by that for the LCDM seed. Each estimate subtracts
the mean inside 1458 pc from the inner mean at 343 sites in one peak.
The first column uses the cell centre. The second integrates constant
density over each cell using six nodes per dimension.

| R (pc) | Centre | Volume | Q rounding bound | LCDM rounding bound |
|---:|---:|---:|---:|---:|
| 365 | 4.22066e-5 | 4.24722e-5 | 3.43e-5 | 1.93e-7 |
| 729 | 4.96881e-5 | 4.98779e-5 | 2.86e-5 | 1.87e-7 |
| 1000 | 5.59776e-5 | 5.61435e-5 | 2.54e-5 | 1.87e-7 |

The centre calculation reproduces each archived rms within 2e-6
relative tolerance. Moving from four to six nodes changes the force
vectors by less than 8e-9 in relative norm. The bounds propagate half
the larger adjacent float32 spacing through absolute weights assuming
round-to-nearest on final storage. They apply to relative vector norms
for the volume calculation. Neither final rounding nor the cell model
accounts for the large disparity. This test leaves upstream transfer
normalization, IC generation and unresolved density structure open.
It measures neither the MOND enhancement nor a present-day disc speed.
