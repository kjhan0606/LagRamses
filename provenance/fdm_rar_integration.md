# FDM integration on the RAR branch

The RAR branch imports the tested FDM changes from source revisions `ced3a0a`, `26cc037`, and `f96f291`. The ordinary AMR cycle advances the wave with particle tracking disabled. With particle tracking enabled, the wave update still follows particle–gravity synchronization. The serial FFT uses normalized mesh coordinates to assign FFT indices and uses the physical box scale in the kinetic cell width. Invalid mappings fail explicitly. The current code limits multi-rank FFT evolution to unit code boxes.

Both changed Fortran files compiled in an isolated FFTW-enabled Intel MPI CPU build of the RAR branch. The imported FDM solver file matches revision `f96f291` byte for byte. The following simulation evidence was produced on the original FDM test branches.

| Archived Grammar check | Result |
| --- | --- |
| 1267359 | In the one-rank 32³ synthetic wave, reconstructing the discrete drift–kick–drift matched the maximum complex amplitude to 2.17 × 10⁻¹⁹ in the unit box and 1.11 × 10⁻¹⁵ for code box length 25. |
| 1267467 | The multi-rank non-unit-box fixture terminated with MPI status 2 and wrote no snapshots. |
| 1267732 | For the 32³ unit-box synthetic density wave, the largest one-rank versus two-rank complex-wave difference at the final output was 2.86 × 10⁻¹³. The small grid exercised the gather and all-reduce route. |
| 1269402 | At the same saved expansion factor the phase-aligned complex RMS difference on halving the timestep was 0.0232 on the 32³ grid and 0.0231 on the 64³ grid. The spatial and temporal convergence of a galaxy calculation remains open. |

The completed diagnostics remain in `/gpfs/kjhan/RAR_QUMOND/analysis/fdm_fft_afterphi_1267359`, `/gpfs/kjhan/RAR_QUMOND/runs/fmg_1267467`, `/gpfs/kjhan/RAR_QUMOND/analysis/fdm_density_wave_mpi_1267732`, and `/gpfs/kjhan/RAR_QUMOND/analysis/fdm_n64_compare_1269402`. The integrated revision still requires a scheduled wave evolution replay. An FDM RAR calculation also requires model-specific transfer functions, a declared FDM mass and abundance, and verified force and phase convergence with the chosen baryonic model.
