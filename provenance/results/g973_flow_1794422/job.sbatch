#!/bin/bash
#SBATCH --job-name=rar-dwarf-flow
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_flow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_flow_%j.err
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
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == original || $mode == paired ) ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g973_flow.sbatch)
d=$base/analysis/g973_flow_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only $mode comparison of MUSIC ICs. No evolution or snapshots. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g973_flow lcdm_g434_trace_density lcdm_g434_mode_pairs; do show "$name.py" >"$name.py";done
for f in inputs.sha256 parents.sha256 artifacts.sha256 COMPLETE; do
    cmp "$ref/$f" <(git -C "$repo" show "$rev:provenance/results/g973_ic_1757119/$f")
done
(cd "$ref"; sha256sum --strict --status -c inputs.sha256 parents.sha256 artifacts.sha256)
sha256sum *.py "$ref"/{inputs.sha256,parents.sha256,artifacts.sha256} >inputs.sha256
dmo=$base/initial_conditions/dmo_parent_z49_n512_1754998
cmp "$dmo/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_parent_ic_1754998/artifacts.sha256")
(cd "$dmo";sha256sum --strict --status -c artifacts.sha256)
sha256sum "$dmo/artifacts.sha256" >>inputs.sha256
if [[ $mode == paired ]];then
    cmp "$new/job.sbatch" <(show g973_tf9.sbatch)
    grep -Fxq G973_TF9_GENERATED_ONLY "$new/COMPLETE"
    (cd "$new";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 metadata.sha256 fields.sha256)
    cmp "$ref/g973/input_powerspec.txt" "$new/g973/input_powerspec.txt"
    sha256sum "$new"/{artifacts.sha256,g973/input_powerspec.txt,inputs.sha256} >>inputs.sha256
fi
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g973_flow.py "$mode"
sha256sum --strict --status -c inputs.sha256
sha256sum *.py flow.json job.sbatch policy.txt revision.txt inputs.sha256 >artifacts.sha256
echo "G973_FLOW_$mode" >COMPLETE
