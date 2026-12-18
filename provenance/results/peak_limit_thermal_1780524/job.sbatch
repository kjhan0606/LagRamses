#!/bin/bash
#SBATCH --job-name=rar-limit-thermal
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_thermal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_thermal_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_limit_thermal.sbatch")
out=$base/analysis/peak_limit_thermal_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_limit_thermal ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
ln -s "$base/runs/peak_parent_lepoch_1780046" reference
ln -s "$base/runs/peak_parent_lepoch_1780374" candidate
grep -Fxq LCDM100_LIMITED_VERIFIED candidate/COMPLETE
(cd candidate;sha256sum --strict --status -c artifacts.sha256)
test -f reference/FAILED
grep -Fq '"positive_after_kicks": false' reference/probe.json
for d in reference candidate;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256)
    grep -Eq '^nstep_coarse= +28 *$' "$d/output_00001/info_00001.txt"
    test -f "$d/output_00001/COMPLETE"
    sha256sum "$d"/{inputs.sha256,probe.json,output_00001/{info_00001.txt,data_00001.h5}} >> sources.sha256
done
cmp reference/effective.nml candidate/effective.nml
cmp reference/selection.json candidate/selection.json
cmp <(grep -E '  (ic8|ssp)/' reference/inputs.sha256) <(grep -E '  (ic8|ssp)/' candidate/inputs.sha256)
if [[ ${2:-base} == fine ]];then
    ln -s "$base/runs/peak_parent_lepoch_1780511" fine
    grep -Fxq LCDM100_LIMITED_HALF_VERIFIED fine/COMPLETE
    (cd fine;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp candidate/selection.json fine/selection.json
    cmp candidate/ramses_final3d fine/ramses_final3d
    cmp <(sed 's/^ aexp_step_limit=0.0125$/ aexp_step_limit=0.025/' fine/effective.nml) candidate/effective.nml
    cmp <(grep -E '  (ic8|ssp)/' candidate/inputs.sha256) <(grep -E '  (ic8|ssp)/' fine/inputs.sha256)
    sha256sum fine/{inputs.sha256,artifacts.sha256} >> sources.sha256
else
    test "${2:-base}" = base
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_limit_thermal.py > comparison.json
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 comparison.json > artifacts.sha256
echo LIMIT_THERMAL_MEASURED > COMPLETE
