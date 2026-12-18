#!/bin/bash
#SBATCH --job-name=rar-torque-ctrl
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_torque_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_torque_control_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_torque_control.sbatch")
out=$base/analysis/peak_torque_control_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_torque_control,peak_torque_kernel,peak_uniform_force,peak_growth_projection,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
prior=$base/analysis/peak_torque_1776848
(cd "$prior";grep -Fxq GAS_TORQUE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
ln -s "$prior" prior
git -C "$repo" show "$rev:provenance/results/peak_gas_motion_1776588/sites.npz" > sites.npz
sha256sum job.sbatch revision.txt provenance/tools/*.py tests/*.py sites.npz prior/torque_*.npz > inputs.sha256
for pair in q:1774530 n:1774584;do
    m=${pair%:*}
    d=$base/runs/peak_parent_${m}epoch_minmod_${pair#*:}
    (cd "$d";grep -Fxq "${m^^}100_EPOCH_VERIFIED" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    ln -s "$d" "$m"
    sha256sum "$d"/{inputs.sha256,artifacts.sha256,summary.json,output_00001/{info_00001.txt,data_00001.h5}} >> inputs.sha256
done
cmp q/ramses_final3d n/ramses_final3d
grep -Fxq ' use_mond=.false.' n/effective.nml
cmp q/effective.nml <(sed 's/^ use_mond=.false.$/ use_mond=.true./' n/effective.nml)
for f in q/ic8/ic_*;do cmp "$f" "n/ic8/${f##*/}";done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_torque_control.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json inputs.sha256 job.sbatch revision.txt control_*.npz > artifacts.sha256
echo PAIRED_GAS_TORQUE_VERIFIED > COMPLETE
