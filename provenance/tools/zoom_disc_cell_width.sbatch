#!/bin/bash
#SBATCH --job-name=rar-disc-cell-width
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/disc_cell_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/disc_cell_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/disc_cell_$SLURM_JOB_ID
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cmp job.sbatch <(show tools/zoom_disc_cell_width.sbatch)
echo "$rev" >revision.txt
show tools/zoom_disc_cell_width.py >measure.py
show results/zoom_disc_radii_1804345/ring_counts.csv >rings.csv
show results/ngc2403_external_halo_1324385/rings.csv >ngc2403.csv
show results/ngc7793_rotation_provenance_20261202/summary.json >ngc7793.json
for run in g434_first_l_1802013 g434_first_q_1802014 g451_first_l_1801736 g451_first_q_1801737 g470_first_l_1801837 g470_first_q_1801838; do
    dir=$base/runs/$run
    (cd "$dir" && test -s COMPLETE && awk '$2=="effective.nml"' artifacts.sha256 | grep ' effective.nml$' | sha256sum --strict --status -c && awk '$2=="rank_0.log"' logs.sha256 | grep ' rank_0.log$' | sha256sum --strict --status -c)
    echo "$dir" >>runs.txt
    sha256sum "$dir"/{artifacts.sha256,logs.sha256,effective.nml,rank_0.log} >>parents.sha256
done
for g in g434 g451 g470; do show "results/zoom_target_grids_1802267/${g}_l.conf" >"$g.conf"; done
sha256sum *.conf runs.txt parents.sha256 ngc*.{csv,json} rings.csv revision.txt job.sbatch measure.py >inputs.sha256
srun /home/kjhan/miniconda3/bin/python -IsB measure.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 parents.sha256 *.conf runs.txt job.sbatch measure.py revision.txt run_geometry.csv pairs.csv summary.csv >artifacts.sha256
echo DISC_CELL_WIDTH_VERIFIED >COMPLETE
