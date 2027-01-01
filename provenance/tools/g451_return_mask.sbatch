#!/bin/bash
#SBATCH --job-name=rar-g451-return-mask
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_return_mask_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_return_mask_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
rev=$1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
py=/home/kjhan/miniconda3/bin/python
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_return_mask.sbatch)
out=$base/analysis/g451_return_mask_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_return_mask test_g451_return_mask; do
    show tools/$name.py >"$name.py"
done
for dir in g451_stellar_lcdm_1919421 g451_stellar_evolution_1919398 peak_q_replay_1792270; do
    mkdir "$dir"
    manifest=artifacts.sha256
    if [[ $dir == peak_q_replay_1792270 ]]; then manifest=logs.sha256; fi
    for file in inputs.sha256 "$manifest"; do
        show "results/$dir/$file" >"$dir/$file"
    done
done
sha256sum job.sbatch revision.txt *.py */*.sha256 >sources.sha256
"$py" -sB -m unittest -v test_g451_return_mask >tests.txt 2>&1
"$py" -IsB g451_return_mask.py . "$base/runs" >measurement.json
sha256sum --strict --status -c sources.sha256
sha256sum tests.txt measurement.json sources.sha256 >artifacts.sha256
echo G451_RETURN_MASK_MEASURED >COMPLETE
