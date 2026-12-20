#!/bin/bash
# Restore the first matched q_PP checkpoint. Suppress every new output.
set -Eeuo pipefail
case "$1" in
    q) sed -e 's/^ nrestart=0$/ nrestart=1/' -e 's/^ foutput=8$/ foutput=1000000000/' -e '/^ outformat=/a\ informat="hdf5"' ;;
    l) sed -e 's/^  nrestart=0$/  nrestart=1/' -e 's/^  nstepmax=16$/  nstepmax=10/' -e 's/^  aout=.*/  aout=1.1/' -e '/^  outformat=/a\  informat="hdf5"' ;;
    *) exit 2 ;;
esac
