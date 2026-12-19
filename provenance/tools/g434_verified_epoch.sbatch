#!/bin/bash
#SBATCH --job-name=rar-g434-epoch
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_verified_epoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_verified_epoch_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_verified_epoch.sbatch)
out=$base/analysis/g434_verified_epoch_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
show tools/g434_verified_epoch.py > check.py
files=(job.sbatch revision.txt check.py)
hold(){
    echo "$1" > HOLD
    sha256sum "${files[@]}" HOLD > hold.sha256
    exit 0
}
case "$mode" in
archive)
    root=$base/runs/qumond_g434_sources_1765639
    audit=$root
    lcdm=$base/runs/lcdm_g434_fullphysics_fresh_1767882
    grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED "$root/COMPLETE"
    grep -Fxq LCDM_G434_FULLPHYSICS_FRESH_Z66_VERIFIED "$lcdm/COMPLETE"
    for f in checkpoint.sha256 summary.json; do
        cmp "$root/$f" <(show results/qumond_g434_adaptive_1765639/$f)
    done
    show results/lcdm_g434_fullphysics_fresh_1767882/artifacts.sha256 | grep -E '  (run.log|verification.json|output_00001/data_00001.h5)$' > historical.sha256
    test "$(wc -l < historical.sha256)" = 3
    (cd "$lcdm"; sha256sum --strict --status -c "$out/historical.sha256") &
    other=$!
    ln -s "$lcdm/output_00001/data_00001.h5" lcdm.h5
    ln -s "$lcdm/run.log" lcdm.log
    ln -s "$lcdm/verification.json" lcdm.json
    files+=(thermal.json historical.sha256)
    ;;
resume)
    root=$base/runs/astra_g434_continue_1781296
    audit=$base/analysis/astra_g434_continue_audit_1781297
    pin=$(cat "$audit/revision.txt")
    [[ $pin =~ ^[a-f0-9]{40}$ ]]
    git -C "$repo" merge-base --is-ancestor "$pin" "$rev"
    cmp "$audit/revision.txt" "$root/revision.txt"
    grep -Fxq "$root" "$audit/source.txt"
    cmp "$audit/job.sbatch" <(git -C "$repo" show "$pin:provenance/tools/astra_g434_continue_audit.sbatch")
    cmp "$root/job.sbatch" <(git -C "$repo" show "$pin:provenance/tools/astra_g434_continue_run.sbatch")
    if [[ -f "$audit/SKIPPED" ]]; then
        (cd "$audit"; sha256sum --strict --status -c skipped.sha256)
        test ! -e "$audit/COMPLETE"
        hold "Skipped by 1781297: $(cat "$audit/SKIPPED")"
    fi
    test ! -e "$base/runs/qumond_g434_sources_1765640/COMPLETE"
    (cd "$audit"; sha256sum --strict --status -c artifacts.sha256)
    if [[ -e "$audit/INCOMPLETE" ]]; then
        test ! -e "$audit/COMPLETE"
        hold "No verified endpoint: $(cat "$audit/INCOMPLETE")"
    fi
    test -s "$audit/COMPLETE"
    (cd "$root"; sha256sum --strict --status -c inputs.sha256) &
    other=$!
    sha256sum "$audit"/{artifacts.sha256,COMPLETE} > parent.sha256
    files+=(parent.sha256)
    ;;
*) exit 2 ;;
esac
(cd "$audit"; sha256sum --strict --status -c checkpoint.sha256)
wait "$other"
cp "$audit/checkpoint.sha256" .
/home/kjhan/miniconda3/bin/python -IsB check.py "$mode" "$root" "$audit"
sha256sum "${files[@]}" checkpoint.sha256 epoch.json > artifacts.sha256
echo "G434_EPOCH_METADATA_ONLY $mode" > COMPLETE
