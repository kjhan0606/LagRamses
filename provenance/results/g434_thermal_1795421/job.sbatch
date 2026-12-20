#!/bin/bash
#SBATCH --job-name=rar-g434-thermal
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_thermal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_thermal_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == baseline || $mode == pair || $mode == rechecked ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_thermal.sbatch)
d=$base/analysis/g434_thermal_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read logs for $mode. Allow 1 GiB. No evolution, dump or backup." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show results/g434_recheck_1794919/sources.sha256 >sources.sha256
sha256sum --strict --status -c sources.sha256
ref=$base/runs/g434_qwork_CnHthPSQ
ln -s "$ref/rank_1.log" reference.log
ln -s "$ref/rank_0.log" master.log
show results/g434_local_1794924/mesh.json >mesh.json
show results/g434_q276_1793793/summary.json >checkpoint.json
show results/g434_qepochs_1794365/epochs.json >epochs.json
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
for name in g434_qepochs g434_qwork g434_track g434_thermal;do show "tools/$name.py" >"$name.py";done
if [[ $mode == rechecked ]];then
    id=${3:?verified recovery job}
    [[ $id =~ ^[0-9]+$ ]]
    checked=$base/analysis/g434_retrack_$id
    cmp "$checked/artifacts.sha256" <(show "results/g434_retrack_$id/artifacts.sha256")
    (cd "$checked"
     grep -Fxq G434_RECHECK_sonic_1794949 COMPLETE
     sha256sum --strict --status -c sources.sha256 inputs.sha256 artifacts.sha256)
    cmp "$checked/track.py" g434_track.py
    ln -s "$checked" sonic
    sha256sum sonic/{rank_*.log,inputs.sha256,artifacts.sha256,tracked.json} >>sources.sha256
    mode=pair
elif [[ $mode == pair ]];then
    ln -s "$base/runs/g434_q279_sonic_98w2xlzz" sonic
    (cd sonic
     grep -Fxq 1794949 job_id
     grep -Fxq 4edf200be82f97c33df24b502f7c6d93a2379cbd revision.txt
     grep -Fxq G434_Q279_SONIC_DIAGNOSTIC_ONLY COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp sonic/job.sbatch <(git -C "$repo" show 4edf200be82f97c33df24b502f7c6d93a2379cbd:provenance/tools/g434_q279_half.sbatch)
    sha256sum sonic/{rank_*.log,inputs.sha256,artifacts.sha256,tracked.json} >>sources.sha256
fi
sha256sum *.py tests/*.py *.json >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g434_thermal.py "$mode"
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 sources.sha256 g434_thermal.py comparison.json cell.csv >artifacts.sha256
echo "G434_FIXED_CELL_${mode}_ONLY" >COMPLETE
