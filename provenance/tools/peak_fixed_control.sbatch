#!/bin/bash
#SBATCH --job-name=rar-fixed-control
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_control_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_fixed_control.sbatch")
out=$base/analysis/peak_fixed_control_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_qfixed_target_1780480" qumond
ln -s "$base/runs/peak_nfixed_target_1780594" newton
ln -s "$base/runs/peak_parent_lepoch_1780374" lcdm
ln -s "$base/analysis/peak_fixed_sites_1780495" pair
grep -Fxq N_FIXED_TARGET_VERIFIED newton/COMPLETE
grep -Fxq Q_FIXED_TARGET_VERIFIED qumond/COMPLETE
grep -Fxq FIXED_SITES_MEASURED pair/COMPLETE
(cd pair;sha256sum --strict --status -c artifacts.sha256 sources.sha256)
for name in peak_fixed_sites peak_limit_thermal ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    cp "pair/$name.py" .
done
git -C "$repo" show "$1:provenance/tools/peak_fixed_control.py" > peak_fixed_control.py
cmp qumond/selection.json newton/selection.json
cmp qumond/ramses_final3d newton/ramses_final3d
cmp qumond/effective.nml <(sed 's/^ use_mond=.false.$/ use_mond=.true./' newton/effective.nml)
cmp <(grep -E '  (ic8|ssp)/' qumond/inputs.sha256) <(grep -E '  (ic8|ssp)/' newton/inputs.sha256)
for d in qumond newton;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256} >> sources.sha256
done
sha256sum pair/{artifacts.sha256,flow.json} >> sources.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_fixed_control.py > control.json
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 control.json > artifacts.sha256
echo FIXED_CONTROL_MEASURED > COMPLETE
