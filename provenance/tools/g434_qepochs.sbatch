#!/bin/bash
#SBATCH --job-name=rar-g434-qepochs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qepochs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qepochs_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
audit=$base/analysis/g434_q279_audit_1794323
parent=$base/runs/qumond_g434_sources_1765640
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ && ( $mode == original || $mode == compare ) ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g434_qepochs.sbatch)
d=$base/analysis/g434_qepochs_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only $mode prefix analysis. No evolution, snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show g434_qepochs.py >audit.py
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
cmp "$audit/sources.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_q279_audit_1794323/sources.sha256")
grep -F "  $parent/rank_0.log" "$audit/sources.sha256" >inputs.sha256
sha256sum tests/*.py >>inputs.sha256
if [[ $mode == compare ]];then
    check_log() {
        local dir=$1
        grep -Fxq "$2" "$dir/job_id"
        grep -Fxq "$3" "$dir/revision.txt"
        cmp "$dir/job.sbatch" <(git -C "$repo" show "$3:provenance/tools/$4")
        sha256sum "$dir"/{job.sbatch,job_id,rank_0.log,revision.txt,effective.nml} >>inputs.sha256
    }
    check_log /gpfs/kjhan/RAR_QUMOND/runs/g434_qwork_CnHthPSQ 1794357 7bbf4588f078b7253cfc67562abbb87ff8fcd96f g434_qwork.sbatch
    check_log /gpfs/kjhan/RAR_QUMOND/runs/g434_q279_half_p6G6pWrj 1794328 a17868540a56f55a0cd86bdbfc5972be9c0baab5 g434_q279_half.sbatch
    for file in /gpfs/kjhan/RAR_QUMOND/runs/g434_qwork_CnHthPSQ/{observed.json,DIAGNOSTIC_ONLY} /gpfs/kjhan/RAR_QUMOND/runs/g434_q279_half_p6G6pWrj/COMPLETE;do
        if [[ -f $file ]];then sha256sum "$file" >>inputs.sha256;fi
    done
fi
sha256sum --strict --status -c inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB audit.py "$mode"
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt audit.py epochs.json inputs.sha256 >artifacts.sha256
echo "G434_PRE_FAILURE_EPOCHS_$mode" >COMPLETE
