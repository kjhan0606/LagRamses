#!/bin/bash
#SBATCH --job-name=rar-dwarf-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_phase_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=$base/initial_conditions/lcdm_g973_l12_1757119
new=$base/initial_conditions/g973_tf9_1794390
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == phase || $mode == fields || $mode == replay ) ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g973_phase.sbatch)
d=$base/analysis/g973_phase_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only $mode comparison of MUSIC ICs. No evolution or snapshots. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g973_phase lcdm_g434_trace_density lcdm_g434_displaced; do show "$name.py" >"$name.py";done
for f in inputs.sha256 parents.sha256 artifacts.sha256 COMPLETE; do
    cmp "$ref/$f" <(git -C "$repo" show "$rev:provenance/results/g973_ic_1757119/$f")
done
(cd "$ref"; sha256sum --strict --status -c inputs.sha256 parents.sha256 artifacts.sha256)
sha256sum *.py "$ref"/{inputs.sha256,parents.sha256,artifacts.sha256} >inputs.sha256
if [[ $mode == replay ]];then
    new=$ref
else
    cmp "$new/job.sbatch" <(show g973_tf9.sbatch)
    grep -Fxq 239b9b4e326411f58564847ff5d1f7097bc8d7d1 "$new/revision.txt"
    cmp "$new/g973/music.conf" <(sed 's/^levelmin_TF = 8$/levelmin_TF = 9/' "$ref/g973/music.conf")
    (cd "$new";sha256sum --strict --status -c inputs.sha256 parents.sha256)
    test -s "$new/g973/wnoise_0010.bin"
    sha256sum "$new"/{job.sbatch,revision.txt,inputs.sha256,g973/wnoise_0009.bin} >>inputs.sha256
    if [[ $mode == fields ]];then
        grep -Fxq G973_TF9_GENERATED_ONLY "$new/COMPLETE"
        (cd "$new"; sha256sum --strict --status -c artifacts.sha256 fields.sha256 metadata.sha256)
        sha256sum "$new"/{metadata.sha256,fields.sha256,COMPLETE} >>inputs.sha256
    fi
fi
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g973_phase.py "$mode" "$new"
sha256sum --strict --status -c inputs.sha256
sha256sum *.py *.json job.sbatch policy.txt revision.txt inputs.sha256 >artifacts.sha256
echo "G973_VALIDATED_$mode" >COMPLETE
