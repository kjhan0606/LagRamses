# Group 434 displaced trace at z = 99

Grammar 1751560 completed in six seconds. The seven input hashes
identify the parent trace, MUSIC geometry, base density header, L12
mask and three L12 CDM displacement fields from 1746560. The script
uses the base cell width and Hubble parameter to recover the box
length in Mpc/h. It follows the GRAFIC slab reader in rounding each
normalised displacement to single precision before adding it to the
cell centre. It wraps coordinates periodically before sampling the mask.

All 8,994,816 children of 2,196 traced parent cells have centres
inside the L12 mask before and after displacement. The largest absolute
shift on one axis is 5.501 L12 cells. This result tests the raw input
footprint. It leaves open the coverage of the interpolation stencil,
the evolved AMR mesh, interlopers from coarser mass classes and the
number of particles bound to the final halo. No snapshots were written.
