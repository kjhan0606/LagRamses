# Two-rank particle ID transport test

Grammar 1755101 ran the [manufactured shear](../../tools/rar_dwarf_transport.py)
at revision 286dd9d. The FFT run assigned 16,384 particles per rank, read
explicit Lagrangian IDs and wrote one 4,071,070-byte output directory at
a = 0.02050959093. The original HDF5 file remains on GPFS.

All 32,768 IDs occurred exactly once and every recovered particle centre
matched its predicted location with zero cell error. Counts crossing the
periodic boundaries in x, y, z were 4064, 5120 and 7168, respectively.
They can overlap. The shift preserves uniform density, with zero kinetic
and potential energy reported. This tests ID association through the
GRAFIC reader and HDF5 output for a small manufactured input. It does
not establish transport accuracy after nonlinear evolution in the 512³
parent. [Audit](audit.json)
