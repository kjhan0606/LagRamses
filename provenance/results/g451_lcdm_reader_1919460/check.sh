#!/bin/bash
set -Eeuo pipefail
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$(cat revision.txt)
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
here=$(mktemp -d /tmp/g451_reader_replay_XXXXXXXX)
cd "$here"
show g451_l13_restart.sbatch >g451_l13_restart.sbatch
sed -n '/^verify(){/,/^}/p; /^        binary=\$parent\/ramses_final3d/,/^        cmp ramses_final3d "\$binary"/p' g451_l13_restart.sbatch >selection.sh
model=l
for level in 12 13; do
    if [[ $level == 12 ]]; then parent=$base/runs/g451_capped_reader_1914115; else parent=$base/runs/g451_first_l_1914693; fi
    for phase in EPOCH Z71-PART; do
        out=$(mktemp -d /tmp/g451_reader_transition_XXXXXXXX)
        parent_marker="G451_L${level}_${phase}_VERIFIED l"
        (
            cd "$out"
            source "$here/selection.sh"
            test "${binary_proof[*]}" = g451_lcdm_restart.sha256
            cmp ramses_final3d "$base/builds/g451_live_reader_l_1897471/source/bin/ramses_final3d"
            echo "level=$level parent=$phase input=$parent"
            sha256sum ramses_final3d g451_lcdm_restart.sha256
        )
        parent=$out
    done
done
