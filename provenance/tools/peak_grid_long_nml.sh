set -eu
level=$1
case "$level" in 6|7) ;; *) exit 2;; esac
case "$2" in gate) steps=2;target=1.1;; target) steps=800;target=0.020;; *) exit 2;; esac
sed -e "s/^ levelmin=8$/ levelmin=$level/" -e "s/^ levelmax=9$/ levelmax=$((level+1))/" \
    -e "s/^ nstepmax=800$/ nstepmax=$steps/" -e "s/^ aout=0.020$/ aout=$target/" \
    -e "s/^ initfile(1)='ic8'$/ initfile(1)='ic$level'/" \
    -e 's/^ ngridtot=8000000$/ ngridtot=2000000/' -e 's/^ nparttot=4194304$/ nparttot=524288/' \
    /gpfs/kjhan/RAR_QUMOND/runs/peak_parent_qepoch_minmod_minuslong_1777188/effective.nml
