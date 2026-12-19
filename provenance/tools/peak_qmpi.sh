#!/bin/bash
# Outputs precede the subsequent force update. The aout threshold lies
# between steps 191 and 192, or 196 and 197 for the low-Z diagnostic.
set -Eeuo pipefail
epoch=0.020304
if [[ ${2:-original} == lowz ]];then epoch=0.020312;fi
case "$1" in
    continuous)
        sed -e 's/^ nstepmax=160$/ nstepmax=200/' -e 's/^ foutput=160$/ foutput=200/' \
            -e 's/^ noutput=1$/ noutput=2/' -e "s/^ aout=1.1$/ aout=$epoch,1.1/" \
            -e 's/^ tout=1.0d100$/ tout=2*1.0d100/' ;;
    resume)
        sed -e 's/^ nstepmax=160$/ nstepmax=200/' -e 's/^ foutput=160$/ foutput=200/' \
            -e 's/^ nrestart=0$/ nrestart=1/' -e '/^ outformat=/a\ informat="hdf5"' ;;
    *) exit 2 ;;
esac
