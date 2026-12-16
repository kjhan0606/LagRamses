# Directional QUMOND response in the Group 434 executable

Grammar 1765807 ran the pinned MPI FFT executable from build
1764118. The initial z=49 publication samples one periodic
density wave at 32³ and 64³. The unoccupied upper AMR level
satisfies the native stage-history guard. The two ranks use the
distributed base-grid FFT. Gas velocities start at zero. No
stellar sources, cooling, or outputs and backups enter the test.
The runner can execute a first internal step, but the diagnostic
uses the publication preceding that step.

The Newtonian external field is half the MOND acceleration. The
first harmonic of the QUMOND potential is divided by the same
harmonic of the Newtonian auxiliary potential. Both use the native
published fields on the same mesh. The ratio also equals the
longitudinal force gain for this harmonic when the same discrete
gradient is used. The expected linear gains are 4/3 parallel to
the field, 5/3 at 45 degrees, and 2 transverse to the field. The
measured 64³ gains are 1.3333337775, 1.6666677271, and 1.9999982012.
All six relative gain errors are below 9.02e-7. The Newtonian
wave has a peak gradient equivalent to about 0.00269 times the
imposed field. The ratio does not check the absolute force error
or verify hydrodynamic growth in an AMR collapse.

The smaller density contrast of 1e-4 in Grammar 1765801
gives three 32³ gain errors below 9.02e-9. The 64³ oblique case
stops at the native 1e-12 phantom conservation criterion before
publishing an initial field. The criterion is unchanged in the
successful 1e-3 run. The amplitude-dependence is consistent with
cancellation in the weak source calculation, but the current
diagnostic does not isolate the failing residual. The failure
precludes applying the result to arbitrarily weak perturbations.
Both raw runs remain on GPFS. The archived checksums identify
the MPI leaf tables, logs, configuration, and exact executable.
