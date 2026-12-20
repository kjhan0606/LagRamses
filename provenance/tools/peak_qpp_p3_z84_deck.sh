#!/bin/bash
# Read the one-step restart deck, keeping its timestep cap and all physics.
set -Eeuo pipefail
case "$1" in
    q) sed 's/^ nstepmax=9$/ nstepmax=161/;s/^ foutput=1000000000$/ foutput=160/' ;;
    l) sed 's/^  nstepmax=10$/  nstepmax=200/;s/^  aout=1.1$/  aout=0.011699877790578905/;s/one interval only/matched epoch near z=84/' ;;
    *) exit 2 ;;
esac
