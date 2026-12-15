#!/bin/bash
#SBATCH --job-name=rar-flux-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/flux_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/flux_audit_%j.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_flux_audit.sbatch")
p=$base/runs/paired_flux_from_1758466
orig=$base/analysis/mesh_audit_1758466
root=$base/analysis/flux_audit_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only z49 gas histories. No simulations or dumps. Budget 128 MiB." > policy.txt
check() {
    (cd "$orig";echo '3c39b9f7aa57be20a9f597cfcffdef9e6228670f08a3cb0e88f210b7a67d3346  artifacts.sha256'|sha256sum --status -c
     sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
    (cd "$p"
     echo '2175d94fc61223cd4db5e0f87859904e9a52411a60358c7e94877fbc1a7dc26e  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     while read -r name lev case n build parent inputs;do
         grep -Fxq FLUX_RUN_FINISHED_REQUIRES_ANALYSIS "$name/COMPLETE"
         grep -Fxq 59745134109ff6a2489f68f8b242cedbeed3a3aa "$name/revision.txt"
         grep -Fq "array=1758520 case=$name " "$name/launch.txt"
         sha256sum --status -c "$name/raw.sha256" "$name/inputs.sha256"
         (cd "$base/$inputs";sha256sum --status -c "$base/runs/$parent/paired_inputs.sha256")
         (cd "$base/runs/$parent";if [[ $lev == 4 ]];then sha256sum --status -c raw.sha256;else sha256sum --status -c "$case/raw.sha256";fi)
     done < <(tail -n +2 cases.txt))
}
check
sha256sum "$orig/artifacts.sha256" "$p"/*/raw.sha256 > parents.sha256
old=$base/runs/paired_growth_from_1757679/source
test "$(git -C "$old" rev-parse HEAD)" = 6dd3c97d8c6e8968511cfdc2de51c57814d5fd63
git -C "$repo" archive "$rev" -- 'provenance/tools/paired*.py' 'provenance/tools/test_paired*.py' tests/qumond_cosmo_step.nml.in tests/check_qumond_cosmo_step.py | tar xf -
tools=$root/provenance/tools
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$tools:$root/tests:$old/provenance/tools:$old/tests"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
sha256sum revision.txt policy.txt parents.sha256 job.sbatch provenance/tools/*.py tests/* > inputs.sha256
(cd "$tools"; "$py" -B -m unittest discover -v -p 'test_paired_*.py') > tests.log 2>&1
"$py" -B "$tools/paired_flux_audit.py" "$p" "$orig" > review.log
check
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 review.log tests.log audit.json growth.csv vectors.csv > artifacts.sha256
echo FLUX_COMPARISON > COMPLETE
