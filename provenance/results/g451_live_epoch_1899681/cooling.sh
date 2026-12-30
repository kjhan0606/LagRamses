#!/bin/bash
# Intel Fortran STOP can exit zero even after a fatal cooling failure.
set -euo pipefail
dir=$1
ranks=$2
[[ $ranks =~ ^[1-9][0-9]*$ ]] || exit 2
for ((i=0;i<ranks;i++));do
    log=$dir/rank_$i.log
    [[ -f $log && -r $log ]] || { echo "Missing or unreadable $log" >&2;exit 2; }
    rc=0
    LC_ALL=C grep -aEinm1 'Too many iterations in solve_cooling|ERROR in solve_cooling' "$log" >&2 || rc=$?
    if ((rc!=1));then echo "Cooling STOP or read error on rank $i in $dir" >&2; exit 1;fi
done
