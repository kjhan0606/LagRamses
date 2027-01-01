#!/bin/bash
#SBATCH --job-name=rar-g451-birth-mass
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_mass_%j.err
# No simulation or snapshot copies. Read the four G451 decks and nine small control files.
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=$base/runs/g451_q_transition_Zlm22Usm
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 3 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_birth_mass.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_birth_mass_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for name in g451_birth_mass g451_birth_mass_limits g451_birth_conditions g451_population g451_live_header \
            peak_qpp_p3_epoch ramses_snapshot_units test_g451_birth_mass; do
    show "tools/$name.py" >"$name.py"
done
show results/g451_birth_conditions_1860574/conditions.json >conditions.json
for name in logs.sha256 parents.sha256; do
    show "results/g451_feedback_age_1923192/measured/$name" >"$name"
done
sha256sum --strict --status -c parents.sha256
decks=("$base/runs/g451_l12_epoch_l_1914121" "$base/runs/g451_l12_epoch_q_1914122"
       "$base/runs/g451_first_l_1914693" "$base/runs/g451_first_q_1914869")
for d in "${decks[@]}"; do
    (cd "$d"; grep -Fxq "$(sha256sum effective.nml)" inputs.sha256)
    sha256sum "$d/effective.nml" >>decks.sha256
done
sha256sum job.sbatch revision.txt *.py conditions.json parents.sha256 logs.sha256 decks.sha256 >inputs.sha256
"$py" -sB -m unittest -v test_g451_birth_mass >tests.log 2>&1
"$py" -sB g451_birth_mass_limits.py "${decks[@]}" >limits.json
(cd "$src"; sha256sum --strict --status -c stage.sha256 snapshots.sha256 "$out/logs.sha256")
"$py" -sB g451_birth_mass.py "$src" >donors.json
(cd "$src"; sha256sum --strict --status -c stage.sha256 snapshots.sha256 "$out/logs.sha256")
sha256sum --strict --status -c inputs.sha256 parents.sha256 decks.sha256
sha256sum inputs.sha256 parents.sha256 logs.sha256 decks.sha256 revision.txt limits.json donors.json tests.log >artifacts.sha256
echo G451_BIRTH_MASS_VERIFIED >COMPLETE
