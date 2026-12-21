#!/bin/bash
#SBATCH --job-name=rar-q-regrid-work
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/q_regrid_work_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/q_regrid_work_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
out=$base/analysis/q_regrid_work_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
show(){ git -C "$repo" show "$rev:provenance/$1"; }
echo "$rev" >revision.txt
cp "$0" job.sbatch
cmp job.sbatch <(show tools/qumond_regrid_work.sbatch)
show tools/qumond_regrid_work.py >measure.py
show results/zoom_outlook_1804380/forecast.json >forecast.json
ln -s "$base/runs" runs
ln -s "$base/runs/peak_warm_l14_1797554" control
(cd control && grep -Fxq L14_WARM_VERIFIED COMPLETE && sha256sum --strict --status -c artifacts.sha256 logs.sha256)
echo peak_qpp_p3_z71_q_1793734 >live.txt
sha256sum forecast.json live.txt control/{artifacts,logs}.sha256 >inputs.sha256
srun /home/kjhan/miniconda3/bin/python -IsB measure.py >result.json
sha256sum job.sbatch measure.py forecast.json live.txt revision.txt inputs.sha256 phases.csv result.json >artifacts.sha256
echo QUMOND_REGRID_WORK_MEASURED >COMPLETE
