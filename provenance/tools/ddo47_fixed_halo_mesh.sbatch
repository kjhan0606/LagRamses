#!/bin/bash
#SBATCH --job-name=rar-d47-halo-mesh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_fixed_halo_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_fixed_halo_mesh_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo47_fixed_halo_mesh.sbatch)
out=$base/ddo47_fixed_halo_mesh_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
table(){
    local src=$1 dest=$2
    show "results/$src/products/rings.csv" >"$dest"
    local checksum
    checksum=$(show "results/$src/artifacts.sha256" | awk '$2=="products/rings.csv" {print $1}')
    echo "$checksum  $dest" >>inputs.sha256
}
for i in {0..5}; do table "ddo47_outer_1756508/$i" "field_$i.csv"; done
table ddo47_wide_1756630 fits.csv
sha256sum --strict --status -c inputs.sha256
show tools/ddo47_fixed_halo_mesh.py >measure.py
srun /usr/bin/python3 -IB measure.py
sha256sum job.sbatch revision.txt inputs.sha256 measure.py ring_mesh.csv summary.csv >artifacts.sha256
echo DDO47_FIXED_HALO_MESH_VERIFIED >COMPLETE
