#!/bin/bash
#SBATCH --job-name=rar-zoom-extend-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:04:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_extend_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_extend_control_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/zoom_extension_control.sbatch)
out=$base/analysis/zoom_extend_control_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch; echo "$rev" >revision.txt
for f in zoom_extension_control.py zoom_resume.py zoom_epoch.py peak_qpp_p3_epoch.py zoom_hydro_runtime.sh g451_resume.sbatch; do show "provenance/tools/$f" >"$f"; done
for f in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$f.py" >"$f.py"; done
src=$base/analysis/zoom_resume_control_1802541
(cd "$src" && grep -Fxq ZOOM_RESTART_CONTROL_VERIFIED COMPLETE && sha256sum --strict --status -c artifacts.sha256)
cmp zoom_hydro_runtime.sh <(git -C "$repo" show 2cc3c944:provenance/tools/zoom_hydro_runtime.sh)
sha256sum "$src/artifacts.sha256" "$base/runs"/{g434_first_q_1802014,g451_first_q_1801737,g470_first_q_1801838}/{rank_0.log,effective.nml} >parents.sha256
fixture=$base/runs/zoom_q_aout_1804858
(cd "$fixture" && grep -Fxq QUMOND_MATCHED_AOUT_RESTART_VERIFIED COMPLETE && sha256sum --strict --status -c artifacts.sha256 checkpoints.sha256)
control=$base/analysis/zoom_epoch_control_1801898
(cd "$control" && sha256sum --strict --status -c artifacts.sha256)
sha256sum "$fixture/artifacts.sha256" "$control/artifacts.sha256" >>parents.sha256
for m in q l; do
    id=1793478
    if [[ $m == l ]]; then id=1793479; fi
    data=$base/runs/peak_qpp_p3_z84_${m}_$id/output_00002/data_00002.h5
    /home/kjhan/miniconda3/bin/python -sB zoom_epoch.py measure "$m" "$data" --cap 22 --fixed-epoch --target 0.011699877790578905 >"$m.json"
    cmp "$m.json" "$control/$m.json"
done
/home/kjhan/miniconda3/bin/python -sB zoom_extension_control.py "$base" >result.json
bash -n g451_resume.sbatch
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt result.json q.json l.json parents.sha256 *.py *.sh g451_resume.sbatch {q,l}/{effective.nml,step621/effective.nml,z39/effective.nml} >artifacts.sha256
echo ZOOM_EXTENSION_CONTROL_VERIFIED >COMPLETE
