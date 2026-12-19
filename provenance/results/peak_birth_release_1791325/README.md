# Failure during transport in the control calculation

The z = 49 test uses the small periodic initial conditions from
[1776598](../peak_dual_restart_1776598/) with a minimum birth level
of 7 and a fixed comoving source width of two L7 cells. The L5 and
L6 mass thresholds are eight reference gas masses each. The remaining
high levels have a threshold of 1e9. The HLLC step uses minmod
reconstruction and no pressure repair.

The control reached L6. At index 4 rank 2 (Fortran rank 3) recorded
four cells with negative internal energy after the hydro update.
The minimum was −3.662e−7 in code units. The subsequent diagnostic
reported the same value. The composite gravitational solver rejected
the state. The label godunov+sync does not imply a separate gravity
kick at this site. The code skips that call when qh_publish is active.
No star or sink had formed. The second case never started.

The diagnostic excerpt and the hashes of the original logs are here.
The full run is in /gpfs/kjhan/RAR_QUMOND/runs/peak_birth_release_1791325.
This result cannot validate the HLLC settings for later dense gas.
