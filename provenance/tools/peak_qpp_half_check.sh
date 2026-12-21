#!/bin/bash
# Run in the reduced-step LCDM directory, with the pinned submission revision.
set -Eeuo pipefail
grep -Fxq "QPP_P3_Z71_HALF_VERIFIED l" COMPLETE
grep -Fxq "${1:?revision}" revision.txt
grep -Fxq "  aexp_step_limit=0.00045" effective.nml
grep -Fxq "  nstepmax=620" effective.nml
grep -Fxq "  aout=0.01387312356273937" effective.nml
grep -Fxq "  pressure_fix=.false." effective.nml
for f in rank_*.log; do
    test -s "$f"
    if grep -Fq 'godunov+sync lev=' "$f"; then exit 1; fi
done
