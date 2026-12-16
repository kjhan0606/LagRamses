# Native QUMOND regrid with an advected zoom tracer

Grammar job 1763964 used four CPU ranks and a small cosmological GRAFIC
fixture with active stellar and black-hole sources. The new passive gas
field stores the initial AMR level divided by 128. During regridding a
parent remains flagged when the mass-weighted tag exceeds the current
level plus one-half in level units. The existing gas mass criterion can
independently refine the cell.

The initial hierarchy contained 1016 leaves. The first adaptive step
increased the count to 1037. Three later regrid operations after the
checkpoint matched between uninterrupted and restarted simulations,
including increases to 1044 and 1051 leaves. Restart also matched the
continuous stellar state to within 6.3e-11 in the maximum reported
relative difference. The restarted HDF5 checkpoint preserved the passive
scalar and its source-mode bit. The final gas tracer mass fraction ranged
from 0.0234360 to 0.0390624. The fixture wrote three small verification
dumps. The matching run must be repeated on the full Group 434 geometry
before extending cosmological evolution.
