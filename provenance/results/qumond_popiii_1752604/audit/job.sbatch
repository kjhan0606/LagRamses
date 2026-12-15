#!/bin/bash
#SBATCH --job-name=rar-q-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_clock_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_clock_audit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1752438
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_clock_audit.sbatch")
old=$base/runs/qumond_popiii_1752465
raw=$base/runs/qumond_popiii_1752604
root=$base/runs/qumond_clock_audit_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
(
 cd "$old"
 echo 'cd7e0e6b2da23ded96fe2067b358575b654d23f4e4a07dac6d70debd6a9cd9b8  results.sha256' |sha256sum -c --status
 sha256sum -c --status results.sha256
)
(
 cd "$raw"
 echo 'e73c7b11c658ce53218e2581cb3402f81fc06e8079a1291b5a84903a95cc901c  inputs.sha256' |sha256sum -c --status
 sha256sum -c --status inputs.sha256
 test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))"
)
git -C "$repo" archive "$1" 'tests/*.py' 'provenance/tools/*.py' |tar -x
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
for name in newtonian qumond qumond_zero;do
    mkdir "$name"
    ln -s "$raw/$name"/{run.log,effective.nml,*.tsv} "$name/"
    sha256sum "$name"/{run.log,effective.nml,*.tsv} >> raw.sha256
    "$python" -EB tests/check_qumond_cosmo_stellar.py "$name" --model "$name" --steps 7 --primordial --integrated > "$name/summary.json"
done
"$python" -EB tests/compare_qumond_cosmo_stellar.py "$root" 7 --zero-field > paired_forces.json
"$python" -EB tests/qumond_thermal_clock.py "$old" "$root" > clock_contrast.json
sha256sum -c --status raw.sha256
sha256sum raw.sha256 job.sbatch revision.txt */summary.json paired_forces.json clock_contrast.json > results.sha256
echo INTEGRATED_CLOCK_AUDIT_COMPLETE > COMPLETE
