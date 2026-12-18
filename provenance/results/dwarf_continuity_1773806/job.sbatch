#!/bin/bash
#SBATCH --job-name=rar-dwarf-id
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_continuity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_continuity_%j.err
set -Eeuo pipefail
umask 077
rev=${1:?revision}
last=${2:?checkpoint}
[[ $last == 2 || $last == 3 ]]
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_continuity.sbatch")
parent=$base/runs/dwarf_z0_1756863
out=$base/analysis/dwarf_continuity_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/rar_dwarf_{checkpoint,continuity}.py | tar -xf -
for i in {1..90};do
    test -f "$parent/output_0000$last/COMPLETE" && break
    sleep 5
done
(cd "$parent";sha256sum --strict --status -c inputs.sha256)
sha256sum job.sbatch revision.txt provenance/tools/*.py "$parent"/{inputs.sha256,effective.nml} > inputs.sha256
for j in $((last-1)) "$last";do
    d="$parent/output_0000$j"
    test -f "$d/COMPLETE"
    sha256sum "$d"/{COMPLETE,info_0000$j.txt,header_0000$j.txt,data_0000$j.h5} >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_dwarf_continuity.py "$parent" "$last" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt summary.json > artifacts.sha256
echo DWARF_ID_CONTINUITY_CHECKED > COMPLETE
