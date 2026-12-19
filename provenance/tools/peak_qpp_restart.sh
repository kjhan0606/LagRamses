#!/bin/bash
# Apply only the output schedule and restart index to the archived step-nine deck.
set -Eeuo pipefail
case "$1" in
    continuous) idx=1; epochs=0.010080,0.010084; count=2 ;;
    split) idx=2; epochs=0.010084; count=1 ;;
    *) exit 2 ;;
esac
sed -e "s/^  nrestart=0$/  nrestart=$idx/" \
    -e 's/^  nstepmax=16$/  nstepmax=11/' \
    -e '/^  outformat=/a\  informat="hdf5"' \
    -e "s/^  noutput=1$/  noutput=$count/" \
    -e "s/^  aout=0.01007596192292711$/  aout=$epochs/" \
    -e "s/^  tout=1.0d100$/  tout=$count*1.0d100/"
