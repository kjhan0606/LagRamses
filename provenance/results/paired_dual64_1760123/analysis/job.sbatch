#!/bin/bash
#SBATCH --job-name=rar-dual64-check
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dual64_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dual64_audit_%j.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_dual64_audit.sbatch")
p=$base/runs/paired_dual_from_1758466
orig=$base/analysis/dual_audit_1760079
large=$base/runs/paired_dual64_from_1760079
root=$base/analysis/dual64_audit_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only z49 gas histories. No simulations or dumps. Budget 128 MiB." > policy.txt
w=$base/runs/lcdm_grid64_links_1759279
m=$base/runs/paired_dual_mass_1760088
unset RAR_CDM64_WITNESS
mkdir witness
cp "$w/exact.txt" witness/sonic.txt
cp "$m/zero64/exact.txt" witness/zero.txt
cp "$m/unit64/exact.txt" witness/unit.txt
checkwitness(){
    local src=$1 original=$2 key=$3
    cmp "$src/exact.txt" "$root/witness/$key.txt"
    for f in gas_base.bin entropy.bin effective.nml paired_force_6.tsv paired_force_7.tsv;do
        cmp "$src/run/$f" "$original/run/$f"
    done
    cmp <(grep -A11 RAR_GLOBAL_INVENTORY_V1 "$src/run/run.log") <(grep -A11 RAR_GLOBAL_INVENTORY_V1 "$original/run/run.log")
    cmp <(grep RAR_SONIC_BUDGET "$src/run/run.log") <(grep RAR_SONIC_BUDGET "$original/run/run.log")
}
check() {
    (cd "$w"
     echo '4e4eddc87b7a537eceab140edfaeb33962f46d72fa5a9c6c0815ac02520d77ad  raw.sha256'|sha256sum --status -c
     sha256sum --status -c raw.sha256 inputs.sha256
     grep -Fxq LCDM_MASS_REPLAY COMPLETE
     checkwitness "$w" "$base/runs/paired_grid64_from_1758659/lcdm" sonic)
    (cd "$m"
     echo '3985325f5de7b94eda2bc00363ba1f4bc7827171a4cc1c9d166062b7701153e7  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     for key in zero unit;do
         name=${key}64
         grep -Fxq DUAL_MASS_REPLAY "$name/COMPLETE"
         grep -Fxq 24e62479e063afbf55a3e2ff3e4ca5cebcd10336 "$name/revision.txt"
         grep -Fq "array=1760116 case=$name " "$name/launch.txt"
         sha256sum --status -c "$name/raw.sha256" "$name/inputs.sha256"
         cmp "$name/execution/ramses_final3d" "$w/execution/ramses_final3d"
         checkwitness "$m/$name" "$large/$name" "$key"
     done)
    (cd "$orig";echo 'd624d76db5fd94427ada6270e731e344200f2a1a3d8a21edeabb4c09828a0bb4  artifacts.sha256'|sha256sum --status -c
     sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
    (cd "$large"
     echo '6deb20461046b8bc48217861a34a2b05ee9ee2795e897f1984213e42c0c40a60  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     for name in zero64 unit64;do
         grep -Fxq DUAL_RUN_FINISHED_REQUIRES_ANALYSIS "$name/COMPLETE"
         grep -Fxq 662e77b95d135f2e56f73e705e31ef4e7c9f7eb7 "$name/revision.txt"
         grep -Fq "array=1760088 case=$name " "$name/launch.txt"
         sha256sum --status -c "$name/raw.sha256" "$name/inputs.sha256"
     done
     (cd "$base/builds/paired_grid64_1758659";sha256sum --status -c inputs.sha256 paired_inputs.sha256)
     (cd "$base/runs/paired_grid64_from_1758659"
      echo '9f6542c4276cd5d560751910276c89ca07ddb2b9c8b2839531cbae07ae6d8103  lcdm/raw.sha256'|sha256sum --status -c
      sha256sum --status -c lcdm/raw.sha256 lcdm/inputs.sha256))
    (cd "$p"
     echo '799620437e27e8e95b70c11f661f02aae7d8b7d0afd4a27da65cba1c4546df2b  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     while read -r name lev case n build parent inputs beta;do
         grep -Fxq DUAL_RUN_FINISHED_REQUIRES_ANALYSIS "$name/COMPLETE"
         grep -Fxq 8d54aa5fe599d42d24821157dfa6380d4c7fafd6 "$name/revision.txt"
         grep -Fq "array=1760056 case=$name " "$name/launch.txt"
         sha256sum --status -c "$name/raw.sha256" "$name/inputs.sha256"
         (cd "$base/$inputs";sha256sum --status -c "$base/runs/$parent/paired_inputs.sha256")
         (cd "$base/runs/$parent";if [[ $lev == 4 ]];then sha256sum --status -c raw.sha256;else sha256sum --status -c "$case/raw.sha256" lcdm/raw.sha256;fi)
     done < <(tail -n +2 cases.txt))
}
check
sha256sum "$orig/artifacts.sha256" "$p"/*/raw.sha256 "$large"/*/raw.sha256 "$w/raw.sha256" "$m"/*64/raw.sha256 witness/*.txt > parents.sha256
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
"$py" -B "$tools/paired_dual_audit.py" "$p" "$large" "$orig" > review.log
check
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 review.log tests.log audit.json growth.csv vectors.csv compact/* > artifacts.sha256
echo DUAL64_COMPARISON > COMPLETE
