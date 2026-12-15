#!/bin/bash
#SBATCH -J rar-cic-review
#SBATCH -p normal
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 00:05:00
#SBATCH -o /gpfs/kjhan/RAR_QUMOND/logs/rar_review_%j.out
#SBATCH -e /gpfs/kjhan/RAR_QUMOND/logs/rar_review_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
t=$base/runs/g434_cool13_1751862
test -f "$t/FAILED"
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_visit_review.sbatch")
d=$base/analysis/g434_visit_$SLURM_JOB_ID
mkdir "$d"
cd "$d"
echo "$1" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$1" provenance/tools/lcdm_g434_visit_review.py provenance/tools/lcdm_g434_force_exposure.py provenance/results/g434_start13_1751233/adaptive | tar -x
src=15f2ec721aaab94bd8976d90470ed5c5f20c9864
git -C "$repo" archive "$src" provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923/reader_density_check.json | tar -x
for path in "$t"/provenance/tools/*.py;do
    f=provenance/tools/${path##*/}
    git -C "$repo" show "$src:$f" > "$f"
    cmp "$f" "$path"
done
(cd "$t/adaptive";sha256sum -c --status inputs.sha256;echo "d63107c07004a8c8847e859535d1123a1ec6966ec40d7b6ff6fd599eba199f28  run.log"|sha256sum -c --status)
args=("$t" "$d/provenance/results/g434_start13_1751233")
if [[ ${2:-} == compare ]];then
    c=$base/runs/g434_start13_1751770
    grep -Fxq G434_STARTUP_COMPARE_COMPLETE "$c/COMPLETE"
    (cd "$c";sha256sum -c --status artifacts.sha256)
    cmp "$t/ramses_final3d" "$c/ramses_final3d"
    for mode in adaptive fixed; do
        (cd "$c/$mode";sha256sum -c --status inputs.sha256)
        cmp "$t/adaptive/selected_inputs.sha256" "$c/$mode/selected_inputs.sha256"
        cmp "$t/adaptive/trace_points.txt" "$c/$mode/trace_points.txt"
    done
    args+=("$c")
fi
python3 -EB provenance/tools/lcdm_g434_visit_review.py "${args[@]}" > review.json
sha256sum revision.txt job.sbatch review.json > artifacts.sha256
touch COMPLETE
