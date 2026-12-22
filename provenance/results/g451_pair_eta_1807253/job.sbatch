#!/bin/bash
#SBATCH --job-name=rar-g451-pair-eta
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_eta_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_eta_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
mode=${2:?control or epoch}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_pair_eta.sbatch")
out=$base/analysis/g451_pair_eta_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev $mode" >revision.txt
for f in g451_pair_eta zoom_checkpoint_outlook; do git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"; done
args=()
for m in q l;do
    case "$mode" in
        control)
            id=1793478; [[ $m == q ]] || id=1793479
            dir=$base/runs/peak_qpp_p3_z84_${m}_$id
            summary=$base/analysis/zoom_epoch_control_1801898/$m.json
            info=$dir/output_00002/info_00002.txt
            grep -Fxq "QPP_P3_Z84_VERIFIED $m" "$dir/COMPLETE"
            ;;
        epoch)
            id=1801899; [[ $m == q ]] || id=1801900
            dir=$base/runs/g451_epoch_${m}_$id
            summary=$dir/summary.json
            info=$dir/output_00001/info_00001.txt
            (cd "$dir"; grep -Fxq "G451_EPOCH_VERIFIED $m" COMPLETE
             sha256sum --strict --status -c artifacts.sha256
             for entry in 'logs.sha256 rank_0.log' 'checkpoint.sha256 output_00001/info_00001.txt';do
                 read -r manifest file <<<"$entry"
                 awk -v file="$file" '$2==file{print; n++} END{if(n!=1)exit 1}' "$manifest" | sha256sum --strict --status -c -
             done)
            ;;
        *) exit 2 ;;
    esac
    sha256sum "$dir/rank_0.log" "$summary" "$info" >>inputs.sha256
    args+=("$dir" "$info" "$summary")
done
/home/kjhan/miniconda3/bin/python -sB g451_pair_eta.py "${args[@]}" >forecast.json
sha256sum job.sbatch revision.txt inputs.sha256 *.py forecast.json >artifacts.sha256
echo "$mode PAIRED_ETA_VERIFIED" >COMPLETE
