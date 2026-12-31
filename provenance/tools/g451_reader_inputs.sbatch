#!/bin/bash
#SBATCH --job-name=rar-g451-inputs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_reader_inputs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_reader_inputs_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
target=${2:-g451}
case "$target" in
    g451) seed_job=${3:-1801685} ;;
    g434|g470|g1059|g487|g503) seed_job=${3:?paired IC job} ;;
    *) exit 2 ;;
esac
[[ $seed_job =~ ^[0-9]+$ ]]
mask_mode=${4:-native}
finest=${5:-12}
case "$finest" in
    12) seed=$base/initial_conditions/${target}_seed_pair_$seed_job
        marker=${target^^}_SHARED_NOISE_Z99_PAIR_VERIFIED ;;
    13) [[ $target == g451 && $mask_mode == native ]]
        seed=$base/initial_conditions/g451_l13_ic_pair_$seed_job
        marker=G451_L13_IC_PAIR_VERIFIED ;;
    *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_reader_inputs.sbatch)
(cd "$seed"; grep -Fxq "$marker" COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
out=$base/initial_conditions/${target}_reader_inputs_$SLURM_JOB_ID
free=$(df -B1 --output=avail "$base"|tail -1)
profile=$(stat -Lc %s "$seed"/l/ics/level_*/ic_refmap | awk '{n+=$1}END{printf "%.0f",n}')
files=7
if [[ $mask_mode == compact ]]; then files=9; fi
((free > files*profile+2*1024**3))
mkdir "$out"; cd "$out"; mkdir q l
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for s in g451_reader_inputs peak_r2_capacity lcdm_g434_metal_layout lcdm_g434_trace_density; do show "tools/$s.py" >"$s.py"; done
if [[ $mask_mode == compact ]]; then
    for s in zoom_compact_mask zoom_trace_mask_capacity; do show "tools/$s.py" >"$s.py"; done
    show results/zoom_trace_mask_capacity_1802588/capacity.json >mask_capacity.json
fi
echo "$target L$finest $mask_mode reader inputs; $((files*profile)) logical bytes, $free free, no simulation or dumps." >policy.txt
for b in q l;do
    if [[ $b == q ]];then
        donor=$base/runs/peak_qpp_p3_epoch_q_1793174
        digest=aa5e174659133e93bb36f723d24e27536316abfb6b2540812f32b677763ee88f
    else
        donor=$base/runs/peak_qpp_p3_epoch_l_1793175
        digest=36425cf81131322742b4fcc591442658d66facfeda98fc7f958fef8bb9e4e39c
    fi
    grep -Fxq "QPP_P3_EPOCH_VERIFIED $b" "$donor/COMPLETE"
    echo "$digest  $donor/effective.nml"|sha256sum --strict --status -c -
    cp "$donor/effective.nml" "donor_$b.nml"
done
/home/kjhan/miniconda3/bin/python -sB g451_reader_inputs.py "$seed" "$target" "$mask_mode" "$finest" >capacity.json
sha256sum "$seed"/{artifacts,inputs,fields}.sha256 *.py donor_{l,q}.nml >inputs.sha256
if [[ $mask_mode == compact ]]; then sha256sum mask_capacity.json >>inputs.sha256; fi
sha256sum {l,q}/ic*/ic_* >views.sha256
cp l/effective.nml lcdm.nml
cp q/effective.nml qumond.nml
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 views.sha256 capacity.json {lcdm,qumond}.nml >artifacts.sha256
echo "${target^^}_PAIRED_READER_INPUTS_VERIFIED" >COMPLETE
