# Group 434 CPU trace build

Grammar 1751717 completed in 172 seconds. The payload manifest digest
is 5183f3492c9664a893196fed208b2fc1646183ae0ae28d5e2dbbc14575e270e0.
The payload and physics source checks passed in the original build
directory under /gpfs/kjhan/RAR_QUMOND/builds/g434_birth_1751717.
Only the small build records are mirrored here.

Both the CPU move and the velocity synchronisation routines came
from patch/cuRamses. The generic pm/move_fine.f90 file described
in the initial mask check illustrates the stencil but did not supply
the linked object. See the [trace design](../../g434_cic_trace.md).
The build alone supplies no evidence about evolved particle coverage.
