#!/bin/bash
#SBATCH --job-name=rar-disc-shells
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_disc_shells_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_disc_shells_%j.err
set -Eeuo pipefail
module purge
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
out=/gpfs/kjhan/RAR_QUMOND/analysis/zoom_disc_shells_${SLURM_JOB_ID:?}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_disc_shells.sbatch)
mkdir "$out"
cd "$out"
echo "$rev" >revision.txt
cp "$0" job.sbatch
for item in zoom_disc_radii_1804507/ring_counts.csv disc_cell_1804354/run_geometry.csv; do
    file=${item#*/}
    show "results/$item" >"$file"
    show "results/${item%/*}/artifacts.sha256" | awk -v f="$file" '$2==f{print;n++}END{if(n!=1)exit 1}' >>inputs.sha256
done
sha256sum --strict --status -c inputs.sha256
show tools/zoom_disc_shells.py >measure.py
/home/kjhan/miniconda3/bin/python -IsB measure.py
sha256sum revision.txt inputs.sha256 job.sbatch measure.py shells.csv summary.csv >artifacts.sha256
echo COMPLETE >COMPLETE
