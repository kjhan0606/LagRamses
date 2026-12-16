# Adaptive QUMOND restart with active stars and black hole growth

Grammar job 1763618 compares a continuous integration with a restart from the same checkpoint at coarse step 4. Both calculations use four ranks. The checkpoint contains 317 stars and one black hole. The restart restores the initial particle refinement level used by the cooling holdback. The earlier test omitted the level, and the resumed mesh lost cells immediately after the split.

The branches reproduce the two changes from 960 to 967 and from 967 to 974 leaves before the comparison at coarse step 8. Both contain 641 stars at step 8. Stellar proper birth times and committed ages agree exactly. The black hole gains \(9.44648\times10^{-11}\) in code mass units after the restart. Gas receives \(4.48258\times10^{-11}\) in code energy units from AGN feedback. The post-checkpoint accretion and heating totals agree to the reported precision.

The full logs, HDF5 files, and executable remain under /gpfs/kjhan/RAR_QUMOND/runs/rar_hilbert_restore_1763618. The test uses a periodic box and preserves the MPI rank count and initial Hilbert ownership throughout the restart.
