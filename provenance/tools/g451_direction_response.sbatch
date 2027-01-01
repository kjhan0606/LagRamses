#!/bin/bash
#SBATCH --job-name=rar-g451-direction-response
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_direction_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_direction_response_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
seed=$base/initial_conditions/g451_seed_pair_1801685
curvature=$base/analysis/g451_curvature_1908099
translation=$base/analysis/g451_translation_1898963
controls=$base/analysis/g451_direction_check_1909404
zero=$base/runs/g451_epoch_q_1801899
imposed=$base/runs/g451_direction_p1_1909415
show() { git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_direction_response.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
grep -Fxq G451_CURVATURE_VERIFIED "$curvature/COMPLETE"
grep -Fxq 'G451_DIRECTION_VERIFIED p1' "$imposed/COMPLETE"
grep -Fxq 'G451_EPOCH_VERIFIED q' "$zero/COMPLETE"
cmp <(sed '/^[[:space:]]*g_ext_mond=/d' "$zero/effective.nml") \
    <(sed '/^[[:space:]]*g_ext_mond=/d' "$imposed/effective.nml")
cmp <(grep '  ramses_final3d$' "$zero/inputs.sha256") <(grep '  ramses_final3d$' "$imposed/inputs.sha256")

out=$base/analysis/g451_direction_response_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Read-only response of the verified positive first-axis and zero-field gas runs. Outputs are compact statistics and provenance.' > output_policy.txt
for name in g451_direction_response g451_curvature g451_translation g451_wave_pair peak_uniform_force \
    rar_zoom_source analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 \
    lcdm_g434_trace_density zoom_paired_ages ramses_snapshot_units; do
    show "tools/$name.py" > "$name.py"
done
(cd "$curvature"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$controls"; sha256sum --strict --status -c artifacts.sha256)
for arm in "$zero" "$imposed"; do
    (cd "$arm"; sha256sum --strict -c checkpoint.sha256)
done > source_checks.txt
(cd "$imposed"; sha256sum --strict --status -c artifacts.sha256)
grep -E '  q/ics/(level_008/ic_(deltab|velb[x-z])|level_009/ic_refmap)$' "$translation/selected.sha256" > initial.sha256
test "$(wc -l < initial.sha256)" -eq 5
(cd "$seed"; sha256sum --strict --status -c "$out/initial.sha256")
cp "$curvature/response.json" curvature.json
cp "$curvature/parent_cells.csv.gz" "$controls/controls.json" "$imposed/measurement.json" .
sha256sum *.py *.json *.sha256 parent_cells.csv.gz source_checks.txt job.sbatch revision.txt output_policy.txt \
    "$zero/checkpoint.sha256" "$imposed/checkpoint.sha256" > inputs.tmp
mv inputs.tmp inputs.sha256

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task=2 env -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH \
    /home/kjhan/miniconda3/bin/python -sB g451_direction_response.py "$seed" \
    "$zero/output_00001/data_00001.h5" "$imposed/output_00001/data_00001.h5"
sha256sum --strict --status -c inputs.sha256
sha256sum response.json inputs.sha256 > artifacts.sha256
echo G451_DIRECTION_RESPONSE_VERIFIED > COMPLETE
