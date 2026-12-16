# Translating the FDM refinement patch at fixed density and velocity modes

Grammar 1766106 repeated the synchronous base-64 all-wave
and HJM–wave calculations with the base density and velocity
inputs from Grammar 1766056. It moved the fixed patch by 20
base-grid cells along x. Only the coarse refinement mask and
the x-coordinate of the refinement center changed. The
density and velocity arrays were reused through symlinks.
The stored masks verified a shift of exactly 40 cells on the
common 128³ analysis grid. All histories used the same 13
accepted parent intervals and reached scale factor 0.0101.

The table gives the percentage of the squared evolved FDM
source difference between the HJM–wave and all-wave
histories. The two boundary bands do not overlap. Each
extends two analysis cells to either side and occupies
1.12 per cent of the box volume.

| Patch used in calculation | At original boundary coordinates | At translated boundary coordinates |
| --- | ---: | ---: |
| Original | 68.55% | 0.0000713% |
| Translated | 0.0000479% | 74.92% |

Using bands of four cells per side instead places 76.17 and
80.89 per cent of the difference around the active boundary
in the original and translated histories, respectively. The
density discrepancy follows the AMR interface while the
physical input modes remain fixed. The reconstructed
box-wide RMS acceleration discrepancy over the evolution
changes from 6.411e-10 to 7.135e-10 in code units. The
translation does not identify the responsible operation
within phase reconstruction, wave boundary evolution, or
mass transfer.

Slurm reported exit 0. Input and artifact checksums passed.
The run wrote four HDF5 files totaling 270284672 bytes
and no backups. [Measured fractions and force norms](shift.json).
