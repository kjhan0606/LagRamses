#!/bin/bash
#SBATCH --job-name=rar-g434-g451-ages
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_extend_ages_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_extend_ages_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1; shift
test "$#" = 4
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_extension_ages.sbatch")
out=$base/analysis/zoom_extend_ages_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for s in zoom_paired_ages ramses_snapshot_units; do git -C "$repo" show "$rev:provenance/tools/$s.py" >"$s.py"; done
for g in g434 g451; do
    args=()
    for m in q l; do
        id=$1; shift
        [[ $id =~ ^[0-9]+$ ]]
        path=$base/runs/${g}_extend_${m}_$id
        (cd "$path"; grep -Fxq "${g^^}_EXTENDED_VERIFIED $m" COMPLETE; sha256sum --strict --status -c artifacts.sha256
         awk '$2=="output_00003/info_00003.txt"{print; found++} END{if(found!=1)exit 1}' checkpoint.sha256 | sha256sum --strict --status -c -)
        args+=("--$m" "$path/output_00003/info_00003.txt" "$path/summary.json")
        sha256sum "$path/artifacts.sha256" "$path/checkpoint.sha256" >>parents.sha256
    done
    /home/kjhan/miniconda3/bin/python -sB zoom_paired_ages.py "${args[@]}" >"$g.json"
done
sha256sum *.py *.json job.sbatch revision.txt parents.sha256 >artifacts.sha256
touch COMPLETE
