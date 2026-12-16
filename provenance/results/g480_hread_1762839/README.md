# Group 480 gas and CDM reader preparation

The [reader check](../../tools/g480_hread.py) reconstructs initial leaves as eight times each level's oct count minus the next level's oct count. It requires the volume sum to be unity and the initial particle count across eight ranks to equal the number of leaves. The [reference](../lcdm_g434_enclosing_z99_1746560/reader_1746923/) uses the same diagnostic binary at cf884fa6. The regression repeats the density and particle checks on its z = 99 log and checks every final density row against the archived summary. No Group 480 solver results are inferred from this regression.

The z = 49 Group 480 deck uses the verified reader configuration with L8–L11 inputs and the ceiling at L11. It uses initial map refinement, CPU FFTW and fine multigrid, gamma 5/3 and MUSCL with LLF. Cooling, heating, star formation, metal production, chemistry, sinks, AGN, dust and radiation transport are intentionally inactive in this reader. A separate hydro evolution deck must enable and verify the intended physics. The purpose here is to measure the actual initialization floor and mass correction on leaves, including cells beyond the raw marked volume. A successful reader can still report material density adjustments.

Grammar 1762839 used revision 4aedada1 with the test argument, one task and 2 GiB. The reconstructed count was 75,559,226 and all reference rows matched. The prepared file was /gpfs/kjhan/RAR_QUMOND/runs/g480_hread_1762839/effective.nml. The regression did not execute lagRamses.

Reader 1762846 was submitted at the same revision with afterok dependencies on 1762785 and 1762839. Its execution path is /gpfs/kjhan/RAR_QUMOND/runs/g480_hread_1762846/effective.nml. It requests eight ranks, 192 GiB and one hour with 4 GiB free-space minimum. The sole scheduled dump at a = 1.1 lies beyond the run, tout = 10¹⁰⁰, and both periodic frequencies are 10⁹. Expect zero snapshot and backup bytes. The runner rejects any output or backup directory and any local HDF5 file.

Verify the preparation record with `sha256sum -c artifacts.sha256`.
