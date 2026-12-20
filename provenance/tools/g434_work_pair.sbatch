#!/bin/bash
#SBATCH --job-name=rar-g434-work-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_work_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_work_pair_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the analysis revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_work_pair.sbatch")
run=/gpfs/kjhan/RAR_QUMOND/runs/g434_work_match_qYiBCYcK
lcdm=$run/trial
lcdm_output=00001
qumond=$base/runs/qumond_g434_sources_1765639
snapshot_number=00005
history=$base/analysis/g434_qhistory_1792599
mode=joint
(cd "$run"
 grep -Fxq 1792588 jobid.txt
 grep -Fxq b11a1648694ded572627195da32dc45dc5019997 revision.txt
 grep -Fxq G434_WORK_MATCHED_THERMAL_CHECKS COMPLETE
 grep -Fxq matched_thermal_checks_passed thermal.txt
 test ! -e HOLD
 test ! -e FAILED
 sha256sum --strict --status -c staged.sha256 artifacts.sha256 inputs.sha256 checkpoint.sha256)
(cd "$history"
 grep -Fxq G434_Q_HISTORY_LOGS_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256
 cmp history.json <(git -C "$repo" show "$rev:provenance/results/g434_qhistory_1792599/history.json"))
qumond_output=$qumond/output_$snapshot_number
qumond_info=$qumond_output/info_$snapshot_number.txt
lcdm_ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008
qumond_ic=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008
(
    cd "$qumond"
    grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
)
target=$(awk '$1=="aexp" && $2=="=" {printf "%.17g\n",$3}' "$qumond_info")
lcdm_snapshot=$lcdm/output_$lcdm_output/data_$lcdm_output.h5
qumond_snapshot=$qumond_output/data_$snapshot_number.h5
out=$base/analysis/g434_work_pair_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base" | tail -1)
budget=1073741824
test "$free" -gt "$budget"
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Group 434 pilot. LCDM uses minmod, QUMOND uses monotonized central slopes. Different inputs and thermal histories.' \
    'No simulation steps, snapshots, or backups. Outputs are compact diagnostics and logs.' \
    "mode=$mode epoch=$target budget_bytes=$budget free_bytes=$free" > output_policy.txt
cat output_policy.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_jeans_snapshot,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
printf '%s  %s\n' \
    bbc971ff5e63c5dfc5ea8b7e6f89a1f89024adb081dc0a8c4616342c9fe6f9d0 "$lcdm_ic/ic_deltab" \
    5f4a3205d219f8a0ba9fe1f2b7a25a6bef9af269d46747d66f706753d3a13ec5 "$qumond_ic/ic_deltab" \
    7c6889848c3dce8ed3e2208479015e17644ccf2b23e99d09bdb05a88bafa84d8 "$lcdm_ic/ic_refmap" \
    f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$qumond_ic/ic_refmap" > inputs.sha256
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py \
    "$run"/{checkpoint.sha256,artifacts.sha256,result.json} "$history/artifacts.sha256" "$lcdm/policy.txt" \
    "$qumond/checkpoint.sha256" "$qumond_info" >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE
        /home/kjhan/miniconda3/bin/python -sB)
"${python[@]}" provenance/tools/g434_jeans_snapshot.py "$lcdm_ic/ic_refmap" "$qumond_ic/ic_refmap" \
        "$lcdm_snapshot" "$qumond_snapshot" jeans.json
"${python[@]}" provenance/tools/g434_matched_density.py "$lcdm_ic/ic_deltab" "$qumond_ic/ic_deltab" \
        "$lcdm_snapshot" "$qumond_snapshot" density.json --expected-aexp "$target"
    "${python[@]}" provenance/tools/g434_matched_thermal.py "$lcdm_ic/ic_refmap" "$qumond_ic/ic_refmap" \
        "$lcdm_snapshot" "$qumond_snapshot" thermal.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch output_policy.txt jeans.json density.json thermal.json > artifacts.sha256
echo G434_WORK_PAIR_DIAGNOSTICS_VERIFIED > COMPLETE
