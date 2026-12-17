# Initial-state scope of the DDO 154 LLF pair

Grammar array `1768536` compares an NFW live gas disc with a QUMOND
live gas disc at 256 cubed. The two jobs use the same fixed stellar
source and the same observational atomic-gas surface-density profile.
The launch manifests contain identical SHA-256 values for
`star_profile_code.dat`, `hi_profile_code.dat`, and
`source_contract.json`. Both jobs use the same LLF method and an
adiabatic equation of state.

The three-dimensional gas states are not identical. The `ic_d`
hashes in the launch manifests are
`00c8ba5a3749d00e04b926fd837d628968dee0264b4cf583a64f306429de4f2a`
for NFW and
`2ecdefba563c5fa326365830965c7ae500728aaee718ad9444915f7b0d8a645b`
for QUMOND. The pressure and horizontal velocity files also have
different hashes. The vertical velocity file has the same hash. A
hash comparison establishes byte identity or difference only. It
does not quantify the difference in a field.

The seeds use separate pressure-supported equilibrium candidates
from `ddo154_hydrostatic_1766934`, not a shared 3D gas state. The
candidate profiles normalize each gas column to the same prescribed
surface density and solve the vertical structure for each force.
Radial pressure and gravity also enter the initial rotation. For
context, the earlier [hydrostatic mesh comparison](../ddo154_hydrostatic_1766945/README.md)
reported mean absolute heights of approximately 0.379–0.381 kpc for
NFW and 0.153–0.155 kpc for QUMOND at R=2.350 kpc across its tested
settings. Those results are equilibrium candidates, not outcomes of
the ongoing LLF pair. The earlier [128-cubed response](../ddo154_live_disc_response_1767065/README.md)
also documents the differing initial equilibria.

The current pair can test the short response of the separate
model-dependent equilibria under the same numerical method. A final
height or speed difference alone cannot isolate the causal effect of
switching gravity on the same 3D gas state. Report initial and final
values separately. A strict common-state gravity comparison requires
a matched 3D density, pressure, and velocity field or an explicit
controlled decomposition. Neither is supplied by this input audit.
The data do not establish a cosmological galaxy or an observational
preference between gravity models.
