#!/bin/bash
#SBATCH --job-name=rar-temp-three
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_three_thermal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_three_thermal_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_three_thermal.sbatch")
out=$base/analysis/peak_three_thermal_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_three_thermal peak_limit_thermal ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
ln -s "$base/runs/peak_parent_lepoch_1780374" coarse
ln -s "$base/runs/peak_parent_lepoch_1780511" half
ln -s "$base/analysis/peak_quarter_recover_1781195" quarter
grep -Fxq LCDM100_LIMITED_QUARTER_VERIFIED quarter/COMPLETE
for d in coarse half quarter;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp coarse/ramses_final3d "$d/ramses_final3d"
    cmp <(grep -E '  (ic8|ssp)/' coarse/inputs.sha256) <(grep -E '  (ic8|ssp)/' "$d/inputs.sha256")
    cmp <(grep -vE '^ (nstepmax|aexp_step_limit)=' coarse/effective.nml) <(grep -vE '^ (nstepmax|aexp_step_limit)=' "$d/effective.nml")
    sha256sum "$d"/{artifacts.sha256,inputs.sha256,summary.json,probe.json} >> sources.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_three_thermal.py > summary.json
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 summary.json > artifacts.sha256
echo THREE_THERMAL_VERIFIED > COMPLETE
