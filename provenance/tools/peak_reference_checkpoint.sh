#!/bin/bash
# Stage both approved schedules for review. Execution requires a matching AUDITED file.
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cd "$repo"
rev=$1
test "$(git rev-parse "$rev^{commit}")" = "$rev"
for name in peak_dual_series peak_zoom_lepoch;do
    cmp "provenance/tools/$name.sbatch" <(git show "$rev:provenance/tools/$name.sbatch")
done
stage(){
    local name=$1 prior=$2 dependency=$3 job root
    shift 3
    job=$(sbatch --hold --parsable --dependency="afterok:$dependency" --kill-on-invalid-dep=yes \
        "provenance/tools/$name.sbatch" "$rev" reference "$@")
    [[ $job =~ ^[0-9]+$ ]]
    root=$base/runs/${name}_$job
    mkdir "$root"
    echo "$rev" > "$root/revision.txt"
    cp "$base/runs/${name}_$prior/effective.nml" "$root/effective.nml"
    cmp "$root/effective.nml" <(git show "$rev:provenance/results/${name}_$prior/effective.nml")
    echo "$job"
}
q=$(stage peak_dual_series 1776625 1782088)
echo "QUMOND $q"
# The first q sets the dependency, and the second is passed as $3.
l=$(stage peak_zoom_lepoch 1776871 "$q" "$q")
echo "LCDM $l"
squeue -j "$q,$l" -o "%i %T %E"
df -h "$base"
