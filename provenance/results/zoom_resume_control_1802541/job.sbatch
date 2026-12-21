#!/bin/bash
#SBATCH --job-name=rar-zoom-restart-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_resume_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_resume_test_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/zoom_resume_control.sbatch)
out=$base/analysis/zoom_resume_control_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch; echo "$rev" >revision.txt
for tool in zoom_resume zoom_epoch peak_qpp_p3_epoch; do show provenance/tools/$tool.py >$tool.py; done
for tool in check_qumond_cosmo_step check_grafic_zoom_reader; do show tests/$tool.py >$tool.py; done
control=$base/analysis/zoom_epoch_control_1801898
(cd "$control"; sha256sum --strict --status -c artifacts.sha256)
seed=$base/initial_conditions/g451_reader_inputs_1801722
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for model in q l; do
 mkdir "$model"; cd "$model"
 if [[ $model == q ]]; then
   prior=$base/runs/peak_qpp_p3_z84_q_1793478; next=$base/runs/peak_qpp_p3_z71_q_1793734
   last=162; tag=before_native_return; nml=qumond
 else
   prior=$base/runs/peak_qpp_p3_z84_l_1793479; next=$base/runs/peak_qpp_p3_z71_l_1793735
   last=177; tag=before_agn; nml=lcdm
 fi
 # Copy only the immutable beginning of the live next-segment log.
 awk -v end="RAR_GLOBAL_INVENTORY_V1[ ]*$tag[ ]+$last " '$0~end{ok=1;exit}{print}END{if(!ok)exit 1}' "$next/rank_0.log" >rank_0.log
 cmp "$prior/output_00002/info_00002.txt" "$next/output_00002/info_00002.txt"
 export PYTHONDONTWRITEBYTECODE=1
 py(){ env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
 py ../zoom_resume.py compare "$model" "$prior" "$prior/output_00002/data_00002.h5" >overlap.json
 mkdir epoch; cp "$control/$model.json" epoch/summary.json
 mkdir epoch/output_00001
 ln -s "$prior/output_00002/data_00002.h5" epoch/output_00001/data_00001.h5
 cp "$seed/$nml.nml" epoch/effective.nml
 (cd epoch
 cp "$base/analysis/zoom_first_mass_1801836/$model.json" initial.json
 cp "$base/analysis/zoom_first_mass_1801833/$model.json" control.json
 args=()
 if [[ $model == l ]]; then args=(--partner "$control/q.json"); fi
 py ../../zoom_epoch.py prepare "$model" output_00001/data_00001.h5 "${args[@]}" >policy.json)
 args=()
 if [[ $model == l ]]; then
   # Example later epoch, used only to exercise schedule construction.
   echo '{"model":"q","step":320,"aexp":0.01387312356273937}' >partner.json
   args=(partner.json)
 fi
 py ../zoom_resume.py prepare "$model" epoch "${args[@]}" >policy.json
 cd ..
done
sha256sum revision.txt job.sbatch *.py {q,l}/{overlap.json,policy.json,rank_0.log,effective.nml} >artifacts.sha256
echo ZOOM_RESTART_CONTROL_VERIFIED >COMPLETE
