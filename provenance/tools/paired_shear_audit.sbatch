#!/bin/bash
#SBATCH --job-name=rar-shear-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/shear_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/shear_audit_%j.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shear_audit.sbatch")
p=$base/runs/paired_shear_1758590
built=$base/builds/paired_shear_1758589
root=$base/analysis/shear_audit_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only shear histories. No simulations or dumps. Budget 128 MiB." > policy.txt
check() {
    (cd "$built"
     echo 'dd3b743d6db1b77d308cd48a56fe17d8d108e4794ac5588548741ecbaeabc201  inputs.sha256' |sha256sum --status -c
     sha256sum --status -c inputs.sha256)
    (cd "$p"
     echo '0e31dd40f72cb6d0aed85848535b3fb635b8e745097ceff446cf4d3c0c36d8bd  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 fields.sha256
     while read -r name other;do
         grep -Fxq SHEAR_RUN_FINISHED_REQUIRES_ANALYSIS "$name/COMPLETE"
         grep -Fxq 754231f21e7c4a1e56c102a6fc393de4752097ab "$name/revision.txt"
         grep -Fq "array=1758618 case=$name " "$name/launch.txt"
         sha256sum --status -c "$name/raw.sha256" "$name/inputs.sha256"
         cmp "$name/execution/ramses_final3d" "$built/source/bin/ramses_final3d"
     done < <(tail -n +2 cases.txt))
}
check
sha256sum "$built/inputs.sha256" "$p/stage.sha256" "$p"/*/raw.sha256 > parents.sha256
old=$base/runs/paired_growth_from_1757679/source
test "$(git -C "$old" rev-parse HEAD)" = 6dd3c97d8c6e8968511cfdc2de51c57814d5fd63
git -C "$repo" archive "$rev" -- 'provenance/tools/paired*.py' 'provenance/tools/test_paired*.py' provenance/tools/{lcdm_parent_source,qumond_parent_spectra,lcdm_g434_music_replay,qumond_noise_replay}.py tests/qumond_cosmo_step.nml.in tests/check_qumond_cosmo_step.py | tar xf -
tools=$root/provenance/tools
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$tools:$root/tests:$old/provenance/tools:$old/tests"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
sha256sum revision.txt policy.txt parents.sha256 job.sbatch provenance/tools/*.py tests/* > inputs.sha256
(cd "$tools"; "$py" -B -m unittest discover -v -p 'test_paired_*.py') > tests.log 2>&1
"$py" -B "$tools/paired_shear_audit.py" "$p" > review.log
check
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 review.log tests.log audit.json heating.csv regions.csv > artifacts.sha256
echo SHEAR_MEASURED > COMPLETE
