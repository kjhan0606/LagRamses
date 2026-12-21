#!/bin/bash
#SBATCH --job-name=d47-ring-errors
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_ring_errors_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_ring_errors_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo47_ring_errors.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo47_ring_errors_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
archive=/home/kjhan/BackUP/rar/data/littlethings/iorio2017/finalrot.zip
echo "$archive" >archive_path.txt
echo "d4c456c65801f65742a6c5b2b377cbd7c05b30db1acca75523554d0b98ce2285  $archive" >inputs.sha256
dir=results/ddo47_ml_mesh_1804462
stage(){
    show "$dir/$1" > "$2"
    show "$dir/artifacts.sha256" | awk -v src="$1" -v dst="$2" '$2==src {print $1 "  " dst}' >>inputs.sha256
}
for i in 0 1; do
    stage "field_$i.csv" "field_$i.csv"
    stage "fine_$i/rings.csv" "fine_$i.csv"
done
stage radial_change.csv radial_change.csv
test "$(wc -l <inputs.sha256)" -eq 6
sha256sum --strict --status -c inputs.sha256
show tools/ddo47_ring_errors.py > measure.py
show tools/ddo47_fixed_halo_mesh.py > ddo47_fixed_halo_mesh.py
srun /usr/bin/python3 -B measure.py
sha256sum revision.txt inputs.sha256 ring_errors.csv forecasts.csv ranges.csv >artifacts.sha256
echo DDO47_RING_ERRORS_COMPLETE >COMPLETE
