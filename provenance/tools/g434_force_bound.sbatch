#!/bin/bash
#SBATCH --job-name=rar-g434-force-bound
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_force_bound_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_force_bound_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pinned source revision}
mode=${2:?Reference or bound}
script=provenance/tools/g434_force_bound.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$script")
out=$base/analysis/g434_force_bound_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_force_bound,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py |
    tar xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py > inputs.sha256
case "$mode" in
    reference)
        test "$#" -eq 2
        root=$base/runs/qumond_g434_sources_1764616
        mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
        (cd "$root"
         grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" >> inputs.sha256
        sha256sum "$root/artifacts.sha256" "$root/checkpoint.sha256" >> inputs.sha256
        args=("$root/output_00003/data_00003.h5" "$mask" "$root/summary.json")
        ;;
    bound)
        test "$#" -eq 3
        [[ "$3" =~ ^[1-9][0-9]*$ ]]
        reference=$base/analysis/g434_force_bound_$3
        newton=$base/runs/qumond_g434_sources_1765311
        timestep=$base/analysis/g434_timestep_fields_1765341
        (cd "$reference"; grep -Fxq G434_FORCE_BOUND_REFERENCE_VERIFIED COMPLETE; sha256sum --strict -c artifacts.sha256)
        (cd "$newton"; grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED COMPLETE; sha256sum --strict -c artifacts.sha256)
        (cd "$timestep"; grep -Fxq G434_QUMOND_TIMESTEP_FIELDS_VERIFIED COMPLETE; sha256sum --strict -c artifacts.sha256)
        grep -Fq 'qumond_g434_sources_1764616/checkpoint.sha256' "$reference/inputs.sha256"
        grep -Fq 'qumond_g434_sources_1764616/checkpoint.sha256' "$timestep/inputs.sha256"
        sha256sum "$reference/artifacts.sha256" "$newton/artifacts.sha256" "$timestep/artifacts.sha256" >> inputs.sha256
        args=("$reference/reference.json" "$newton/summary.json" "$timestep/fields.json")
        ;;
    *) exit 2 ;;
esac
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_force_bound.py \
    "$mode" "${args[@]}" "$mode.json"
sha256sum inputs.sha256 "$mode.json" > artifacts.sha256
printf 'G434_FORCE_BOUND_%s_VERIFIED\n' "${mode^^}" > COMPLETE
