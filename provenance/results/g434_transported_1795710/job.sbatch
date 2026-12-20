#!/bin/bash
#SBATCH --job-name=rar-g434-transport
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_transported_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_transported_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/g434_transported.sbatch)
out=$base/analysis/g434_transported_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'First four transport stages only. Read enclosed records from 1795339, no evolution or new snapshots. Allow 1 GiB.' >policy.txt
d=$base/runs/g434_q279_follow_wB3Cd9fk
grep -Fxq 1795339 "$d/job_id"
grep -Fxq 32b5f9242ea714e5de8fbdd3e68c52be07b756c9 "$d/revision.txt"
cmp "$d/job.sbatch" <(git -C "$repo" show 32b5f924:provenance/tools/g434_q279_half.sbatch)
(cd "$d";sha256sum --strict --status -c inputs.sha256)
cp "$d"/{minmod.json,response.csv,g434_qwork.py,inputs.sha256} .
mv inputs.sha256 run.sha256
cmp minmod.json <(show results/g434_q279_minmod_1794932/summary.json)
cmp response.csv <(show results/g434_cold_1794939/response.csv)
show results/g434_thermal_1795421/cell.csv >other.csv
show tools/g434_track.py >track.py
show tools/g434_transported.py >measure.py
extract(){
    for rank in {0..15};do
        awk -v rank="$rank" '($1=="G434_TRACK_V1" || $1=="G434_QWORK_V1") && $2>=276 && $2<280 {print rank,$0}' "$d/rank_$rank.log"
    done
}
extract >records.txt
sha256sum job.sbatch revision.txt policy.txt *.py *.json *.csv run.sha256 records.txt >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB measure.py
cmp records.txt <(extract)
sha256sum --strict --status -c inputs.sha256
sha256sum *.py *.csv *.json *.txt job.sbatch run.sha256 inputs.sha256 >artifacts.sha256
echo G434_TRANSPORT_276_279_ONLY >COMPLETE
