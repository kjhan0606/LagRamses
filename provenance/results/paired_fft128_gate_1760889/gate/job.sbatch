#!/bin/bash
#SBATCH --job-name=rar-fft128-sums
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft128_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft128_recheck_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_fft128_recheck.sbatch")
# Reanalyse the completed gate, without repeating the two gas steps.
old=/gpfs/kjhan/RAR_QUMOND/runs/paired_fft128_1760865_d2ceee82
root=${2:?stage}
digest=${3:?digest}
[[ "$root" == "$base/runs/paired_fft128_1760865_${rev:0:8}" && $digest =~ ^[a-f0-9]{64}$ ]]
(cd "$old"
 echo '6269fdfb62192b5c3b90dc76c9db967da31e21675bf1270d03de62a240615493  gate/raw.sha256'|sha256sum -c --status
 sha256sum -c --status stage.sha256 parents.sha256 gate/{inputs,raw}.sha256
 grep -Fq 'Run completed' gate/run/run.log
 test -e gate/REVIEW_REQUIRED)
cd "$root"
echo "$digest  stage.sha256"|sha256sum -c --status
sha256sum --status -c stage.sha256 parents.sha256
for f in build.txt reference.txt parents.sha256 */run/effective.nml;do cmp "$f" "$old/$f";done
for l in ic7 ic8;do test "$(realpath -e gate/$l)" = "$(realpath -e "$old/gate/$l")";done
mkdir gate/execution
cp "$0" gate/job.sbatch
echo "$rev" > gate/revision.txt
echo "job=$SLURM_JOB_ID replay of 1760878 under $old/gate. No solver launch." > gate/launch.txt
cp "$base/logs/paired_fft_run_1760878.err" gate/initial_check.err
for f in run.log entropy.bin gas_base.bin;do ln -s "$old/gate/run/$f" "gate/run/$f";done
git -C "$repo" archive "$rev" -- provenance/tools/{paired_fft_verify,paired_growth,paired_harmonics,paired_response,paired_step_inventory,paired_first_step,paired_sonic,paired_mesh_audit}.py tests/qumond_parent_force.py |tar xf - -C gate/execution
sha256sum stage.sha256 "$old/gate/raw.sha256" gate/{launch.txt,revision.txt,job.sbatch,initial_check.err,execution/provenance/tools/*.py,execution/tests/*.py} > gate/inputs.sha256
sha256sum gate/{inputs.sha256,run/*} > gate/raw.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$root/gate/execution/tests" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
/home/kjhan/miniconda3/bin/python -B gate/execution/provenance/tools/paired_fft_verify.py "$root/gate" "$(cat reference.txt)" qumond 2 7 > gate/audit.json
grep -Fq '"ordered_sums"' gate/audit.json
sha256sum --status -c gate/{inputs,raw}.sha256
sha256sum gate/{inputs.sha256,raw.sha256,audit.json} > gate/artifacts.sha256
echo FFT_RUN_VERIFIED > gate/COMPLETE
