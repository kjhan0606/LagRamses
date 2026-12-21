#!/bin/bash
#SBATCH --job-name=rar-lcdm-transport
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_lcdm_transport_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_lcdm_transport_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show zoom_lcdm_transport.sbatch)
out=$base/analysis/zoom_lcdm_transport_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show zoom_lcdm_transport.py >measure.py
live=$base/runs/peak_qpp_p3_z71_l_1793735
old=$base/runs/peak_qpp_p3_z84_l_1793479
cmp "$live/ramses_final3d" "$old/ramses_final3d"
grep -Fq 'godunov[+]sync lev=' "$live/runner.sh"
for dir in "$old" "$live" "$base"/runs/{g451_first_l_1801736,g434_first_l_1802013};do
    (cd "$dir"; sha256sum --strict --status -c inputs.sha256
     if [[ $dir != "$live" ]]; then test -s COMPLETE;sha256sum --strict --status -c logs.sha256;fi)
    sha256sum "$dir"/{inputs.sha256,effective.nml} >>inputs.sha256
done
date -Is >sampled.txt
/home/kjhan/miniconda3/bin/python -IsB measure.py >report.json
sha256sum revision.txt job.sbatch measure.py inputs.sha256 sampled.txt report.json >artifacts.sha256
echo LCDM_THERMAL_LOG_AUDIT >COMPLETE
