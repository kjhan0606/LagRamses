# Exact-donor QUMOND gravity-work shadow relink

Grammar 1767962 compiled and linked the diagnostic in four seconds and reported `QUMOND_TRANSPORT_WORK_SHADOW_RELINK_VERIFIED`. The build compares the original hydro source byte for byte against source revision 8e0319abfdea32c20414e68d004b35db7141b0ae and the preserved donor source. It uses the verified parent FFT executable's original link object list, with only `godunov_fine.kjhan.o` replaced by the diagnostic-enabled object. No physics fields, flux or source updates are changed. The original executable and checkpoint remain intact. The diagnostic environment switch is off unless set to one.

The short z49 replay gate (1767968) uses the original stellar-enabled parent mode, LLF slope zero and pressure correction disabled. The near-failure replay (1767969) depends on the completed a=0.045 checkpoint from 1767929 and an accepted short diagnostic gate. Both runs suppress new snapshots and backups. The build verifies compilation and linkage, not a measured explanation of the negative thermal energy. The subsequent run logs provide that evidence.

The archive preserves the patch, pinned revisions, compiler, link log, symbols and manifests. The diagnostic binary and original build products are retained at the GPFS paths recorded in the manifests.
