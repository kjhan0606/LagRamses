#!/bin/bash
#SBATCH --job-name=rar-shell-check
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_shell_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_shell_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shell_check.sbatch")
last=${2:?finest level}
[[ "$last" == 5 || "$last" == 6 ]]
d=$base/analysis/paired_shell_check_${SLURM_JOB_ID:?}
current=$base/runs/paired_dense_1760211
narrow=$base/runs/paired_dense_1759177
parent=$base/analysis/paired_harmonics_1760189
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$last" > last.txt
echo "Read gas inventories and compare matched runs. No dumps or new evolution. Reserve 128 MiB." > policy.txt
test "$(df -B1 --output=avail "$base" |tail -1)" -gt 134217728
check() {
    (cd "$parent"
     grep -Fxq HARMONICS_COMPLETE COMPLETE
     echo "4ea329cfe46e2bd6194e0b2c1d19fa99b36b47e32cf87f142a937895b773022d  artifacts.sha256"|sha256sum -c --status
     sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
    for root in "$narrow" "$current";do
        (cd "$root"
         if [[ $root == "$narrow" ]];then
             want=96d961c2c649d2e497e36e92a8281bc9f41d6b307363b64cbb0fb0d3f8eb4ef4
             array=1759182
             runner=47240bd9d3b589e3f1f98f2d0d1eb1d3f65dc21e
         else
             want=586ac19dedcab475a96f55ee77f9b63301bca79e844b418faaf221362b8cc249
             array=1760232
             runner=66e8d933ef13a8a69353ec742999f2c29747f4bb
         fi
         echo "$want  stage.sha256"|sha256sum -c --status
         sha256sum --status -c stage.sha256 fields.sha256 builds.sha256
         for ((l=5;l<=last;l++));do
             for name in "$l"/{newtonian,qumond};do
                 grep -Fxq DENSE_RUN_REQUIRES_ANALYSIS "$name/COMPLETE"
                 grep -Fxq "$runner" "$name/revision.txt"
                 grep -Fq "array=$array case=$name " "$name/launch.txt"
                 sha256sum --status -c "$name/raw.sha256" "$name/inputs.sha256"
             done
         done)
    done
}
check
sha256sum "$parent"/artifacts.sha256 "$current"/stage.sha256 "$narrow"/stage.sha256 > parents.sha256
for ((l=5;l<=last;l++));do
    sha256sum "$current/$l"/*/raw.sha256 "$narrow/$l"/*/raw.sha256 >> parents.sha256
done
old=$base/runs/paired_growth_from_1757679/source
test "$(git -C "$old" rev-parse HEAD)" = 6dd3c97d8c6e8968511cfdc2de51c57814d5fd63
git -C "$repo" archive "$rev" -- 'provenance/tools/paired*.py' 'provenance/tools/test_paired*.py' provenance/tools/{lcdm_parent_source,qumond_parent_spectra,lcdm_g434_music_replay,qumond_noise_replay}.py tests/{qumond_parent_force.py,qumond_cosmo_step.nml.in,check_qumond_cosmo_step.py} | tar xf -
tools=$d/provenance/tools
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$tools:$d/tests:$old/provenance/tools:$old/tests"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
sha256sum last.txt revision.txt policy.txt parents.sha256 job.sbatch provenance/tools/*.py tests/* > inputs.sha256
(cd "$tools"; "$py" -B -m unittest discover -v -p 'test_paired_*.py') > tests.log 2>&1
"$py" -B "$tools/paired_shell_check.py" "$current" "$narrow" "$parent" "$last" > review.log
check
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 review.log tests.log audit.json *.csv *.npz > artifacts.sha256
echo SHELL_CHECK_COMPLETE > COMPLETE
