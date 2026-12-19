# Test of the first-step checks on the earlier zoom

Grammar 1790423 ran the checks from 4c9a4054 against the **l_PP** logs
from QUMOND 1781562 and ΛCDM 1781289. The QUMOND reader reconstructed
the initial mesh and time step from the log. Every field in the old
summary agreed exactly. The two logs gave a = 0.01000222816632185.
The relative difference between the ΛCDM tagged gas mass and the
prediction from the initial fields was 8.88 × 10⁻¹⁶.

This replay tests the readers before their use at q_PP. It does not
evolve either model or test the new QUMOND cloud widths. The latter
check needs the new executable and the q_PP log. Both input and
artifact manifests passed at the run site. The artifact manifest can
be checked here with `sha256sum -c artifacts.sha256`.
