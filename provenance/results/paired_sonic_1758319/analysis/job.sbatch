#!/bin/bash
#SBATCH --job-name=rar-sonic-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/sonic_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/sonic_audit_%j.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_sonic_audit.sbatch")
new=$base/runs/paired_sonic_from_1757995
p=$base/runs/paired_growth_from_1757725
m=$base/runs/paired_growth_from_1757779
root=$base/analysis/sonic_audit_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only z49 gas histories. No simulations or dumps. Budget 128 MiB." > policy.txt
check() {
    (cd "$p";echo '83886c52b0b4dba18d6a639b974219a21cfc59f8fb0ef6c5ff935a5dd0d09932  raw.sha256' |sha256sum --status -c)
    (cd "$m";echo 'a94e04d26c686ee283f2b61d14233526452da2540dec6db6740072e2a4a0040c  raw.sha256' |sha256sum --status -c)
    (cd "$new";echo 'f367d38ede157da1a977e5f6d1ead1f1ef18bebc09db4203c24468c1297683df  raw.sha256' |sha256sum --status -c)
    for src in "$p" "$m" "$new";do
        (cd "$src";sha256sum --status -c raw.sha256 inputs.sha256 stage.sha256)
        (cd "$base/analysis/qumond_parent_spectra_1757442";sha256sum --status -c "$src/paired_inputs.sha256")
    done
}
check
sha256sum "$new"/raw.sha256 "$p"/raw.sha256 "$m"/raw.sha256 > parents.sha256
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
"$py" -B "$tools/paired_sonic.py" "$new" "$p" "$m" > review.log
check
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 review.log tests.log audit.json growth.csv differences.csv history.csv > artifacts.sha256
echo SONIC_COMPARISON > COMPLETE
