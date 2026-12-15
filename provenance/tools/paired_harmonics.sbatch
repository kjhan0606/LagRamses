#!/bin/bash
#SBATCH --job-name=rar-harmonics
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_harmonics_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_harmonics_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_harmonics.sbatch")
d=$base/analysis/paired_harmonics_$SLURM_JOB_ID
in=$base/runs/paired_dense_1759177
prev=$base/analysis/dense_audit_1759401
test "$(df -B1 --output=avail "$base" |tail -1)" -gt 134217728
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read gas end states and compute spectral forces. No evolution or dumps. Reserve 128 MiB." > policy.txt
check() {
   (cd "$prev"
    grep -Fxq DENSE_SEED_COMPARISON COMPLETE
    echo '8757cebf7d120ddf59b2511ccfc62706430eff74c301de8eb87f586e45ad9949  artifacts.sha256' |sha256sum --status -c
    sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
   (cd "$in"
    sha256sum --status -c stage.sha256 fields.sha256 builds.sha256
    for lev in 5 6;do
        old=$(cat "$lev/prior.txt")
        if [[ $lev == 5 ]];then test "$old" = "$base/runs/paired_mesh_from_1758414"
        else test "$old" = "$base/runs/paired_grid64_from_1758659";fi
        for br in newtonian qumond;do
            sha256sum -c --status "$lev/$br/raw.sha256" "$lev/$br/inputs.sha256"
            (cd "$old";sha256sum -c --status "$br/raw.sha256" "$br/inputs.sha256")
        done
    done)
}
check
sha256sum "$prev"/{artifacts,inputs,parents}.sha256 "$in"/{stage,fields,builds}.sha256 > parents.sha256
for f in paired_harmonics test_paired_harmonics;do git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py";done
git -C "$repo" show "$rev:tests/qumond_parent_force.py" > qumond_parent_force.py
sha256sum *.py policy.txt revision.txt job.sbatch parents.sha256 > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
py=/home/kjhan/miniconda3/bin/python
"$py" -B -m unittest -v test_paired_harmonics > tests.log 2>&1
"$py" -B paired_harmonics.py "$in" > check.log
check
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 tests.log check.log *.csv clock.json *.npz > artifacts.sha256
echo HARMONICS_COMPLETE > COMPLETE
