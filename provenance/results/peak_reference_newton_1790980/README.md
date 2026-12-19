# Calibrated Newtonian gas control for the 100 Mpc/h parent

Grammar 1790980 changed only use_mond in the [QUMOND gate](../peak_reference_gate_1781075/).
The executable, stellar tables and GRAFIC fields have identical hashes.
Both runs used the same 16 MPI ranks, two steps of 0.0425, no CDM and
the same matter plus Λ expansion. Neither wrote a snapshot or backup.
Cooling and stellar enrichment were enabled. The runs formed no stars
or sinks. The uniform mesh does not resolve AGN feedback.

The first RAR_QUMOND_PUBLICATION_V1 records in the respective rank_0.log
files precede the first hydro update at z = 99. The 256³ cells have
identical initial gas fields at this point. The RMS accelerations in
code units are 6.2928133252e-7 with QUMOND and 6.9234300694e-8 with
Newtonian gravity. Their ratio is 9.08916. The Newtonian record has
zero phantom sources. At a = 0.01001894109 the ratio reaches 9.09755
([comparison.json](comparison.json)). At that time gas motions already
respond to different forces. The maximum Newtonian field residual was
6.18e-13 or less. All seven measured thermal stages were positive and
the face balance and work checks passed. No flux corrections activated.

Grammar 1790987 repeats this control from the initial conditions to the
first crossing of a = 0.020. It matches QUMOND 1781089, with a target
of 621 updates. The effective namelist is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_reference_newton_1790987/effective.nml`.
Its SHA256 is 6d0aca84f0e4c208d638cb98f561baf5f8572c2c354ddd48acacf947dd0b5acd.
One HDF5 dump is expected at z ≈ 49, 3.38 GiB based on the paired run,
with no backup. The budget is 10 GiB with 152 TiB free at staging.

This experiment controls for the initial fields and expansion when
switching gravity. The science comparison with ΛCDM still requires
the separate live CDM run. None of these early RMS measurements are
radial accelerations in a galaxy.
