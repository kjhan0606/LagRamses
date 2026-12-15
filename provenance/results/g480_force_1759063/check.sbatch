#!/bin/bash
#SBATCH --job-name=rar-g480-recheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_recheck_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_recheck.sbatch")
low=$base/initial_conditions/dmo_g480_l11_1758457
orig=$base/runs/g480_force_l11_1758966
root=$base/runs/g480_force_l11_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > check_revision.txt
cp "$0" check.sbatch
grep -Fxq runner=d357e3c1e99313802a53c315cb8a291d8a47f23b "$orig/revision.txt"
(cd "$orig"; sha256sum -c --status inputs.sha256 parents.sha256)
(cd "$low"; sha256sum -c --status inputs.sha256 artifacts.sha256)
if compgen -G "$orig/output_*" || compgen -G "$orig/backup_*" || compgen -G "$orig/*.h5"; then exit 1; fi
sha256sum "$orig"/{forces.bin,run.log,inputs.sha256,parents.sha256} > source.sha256
for f in forces.bin run.log ramses_final3d; do ln -s "$orig/$f" .; done
cp "$orig"/{inputs.sha256,parents.sha256,storage.txt,effective.nml,reference.json,revision.txt,job.sbatch,target.xyz} .
ref=provenance/results
git -C "$repo" archive "$rev" provenance/tools "$ref/g480_members_1758840" "$ref/g480_reader_1758652" "$ref/g480_reader_1758575/target.xyz" | tar -xf -
(cd "$ref/g480_members_1758840"; sha256sum -c --status artifacts.sha256)
cmp "$ref/g480_reader_1758652/reader.json" reference.json
cmp "$ref/g480_reader_1758575/target.xyz" target.xyz
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EB provenance/tools/g480_force.py check "$low" 11
sha256sum -c --status source.sha256 inputs.sha256 parents.sha256
sha256sum check_revision.txt check.sbatch source.sha256 inputs.sha256 run.log reader.json regions.csv forces.bin > artifacts.sha256
echo G480_INITIAL_FORCE_ONLY > COMPLETE
