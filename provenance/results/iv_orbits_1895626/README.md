# First coupled step of the DDO 154 gas, disc particles and halo

The compiled solver reproduces the discrete force of gas and particles
at the start of the step in all three branches. Both particle populations
change position and velocity. The masses agree with the input values by
particle ID. The relative gas mass discrepancy is 2.22e-16 in each branch.

| Branch | Step duration (Myr) | Disc rms shift (pc) | Halo rms shift (pc) | Relative force L2 error |
| --- | ---: | ---: | ---: | ---: |
| [QUMOND at 45°](plus/report.json) | 0.098587 | 1.965 | — | 7.66e-14 |
| [QUMOND at 225°](minus/report.json) | 0.098587 | 1.965 | — | 7.67e-14 |
| [Newtonian gravity with a halo](halo/report.json) | 0.098588 | 1.965 | 4.232 | 3.00e-14 |

The [initial conditions](../../tools/iv_orbits.py) use the [original gas](../iv_live_1894544/)
in a periodic 20 kpc box. We sample the stellar mass profile with
131,072 collisionless particles. A common velocity field assumes circular
motion in the isolated QUMOND potential and a vertical dispersion based
on the local orbital frequency. Only the Newtonian model includes another
1,048,576 particles representing a spherical halo. Its density tapers
between 8 and 9.6 kpc. A spherical Jeans estimate supplies an isotropic
Gaussian velocity dispersion. Antipodal phase-space pairs suppress the
initial dipole. Both populations use the generic particle type 0. The ID
ranges distinguish them. No dark halo enters the QUMOND source.

The imposed uniform Newtonian field has strength 0.003 a₀ in the disc
plane. It cancels from the relative Newtonian dynamics. No explicit
companions fit at ±32 kpc in this box. The reference deposits the initial
particles by cloud in cell and independently evaluates the same periodic
discrete operators at 128³. In rings.csv gravity refers to that initial
force and the gas velocities refer to the end of the first step.
The agreement tests coupling, with no resolution or equilibrium claim.
The adiabatic gas has no star formation, cooling or feedback. These runs
do not measure H I kinematics in a cosmological galaxy.

Grammar 1895622 stopped before the solver when the particle table failed
the shape check. Job 1895626 used corrected Cartesian columns. Its
[script](job.sbatch) verified the input and build checksums and removed
only the temporary local working directory. The three per-branch digests
identify those temporary files. The [policy](policy.txt) records the
effective input paths. Use `sha256sum -c artifacts.sha256` in this archive.
