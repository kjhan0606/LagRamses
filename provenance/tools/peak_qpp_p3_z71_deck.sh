#!/bin/bash
# Only the restart number, stopping condition and single scheduled dump change.
set -Eeuo pipefail
case "$1" in
    q) sed 's/^ nrestart=1$/ nrestart=2/;s/^ nstepmax=161$/ nstepmax=321/;s/^ foutput=160$/ foutput=320/' ;;
    l) sed 's/^  nrestart=1$/  nrestart=2/;s/^  nstepmax=200$/  nstepmax=440/;s/^  aout=0.011699877790578905$/  aout=0.01387312356273937/;s/near z=84/near z=71/' ;;
    *) exit 2 ;;
esac
