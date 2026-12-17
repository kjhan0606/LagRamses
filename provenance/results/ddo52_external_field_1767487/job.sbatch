#!/bin/bash
#SBATCH --job-name=rar-ddo52-force-grid
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_force_grid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_force_grid_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full Git revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_force_resolution.sbatch")
options=()
products=(resolution_rings.csv resolution_gaps.csv resolution_summary.json)
program='Fixed 64 kpc periodic box, same mass maps and halo family on 128/256/512 meshes'
complete=DDO52_FORCE_GRID_COMPLETE
suffix=force_grid
extra=()
case "${2:-}" in
    "") ;;
    --projection)
        options=(--projection)
        extra=(provenance/results/ddo52_vector_1746290/curvature.csv)
        products=(projection.csv projection_sphere.csv projection_stability.csv projection_margins.csv "${extra[@]}")
        program='Second- and fourth-order gradient projections and sector margins on both DDO 52 maps'
        complete=DDO52_PROJECTION_COMPLETE
        suffix=projection
        ;;
    --vector-grid)
        options=(--vector-grid)
        extra=(provenance/results/ddo52_vector_1746290/curvature.csv)
        products=(frames.csv axis_fit.csv sector_bounds.csv vector_grid.csv vector_drift.csv "${extra[@]}")
        program='Fixed 64 kpc box, three meshes and three angular samplings for both H I maps'
        complete=DDO52_VECTOR_GRID_COMPLETE
        suffix=vector_grid
        ;;
    --photometry)
        options=(--photometry)
        products=(photometry_rings.csv photometry_gaps.csv)
        program='Fixed 64 kpc periodic box and 256-cubed mesh, three stellar-light normalizations'
        complete=DDO52_PHOTOMETRY_COMPLETE
        suffix=photometry
        ;;
    --box-sensitivity)
        options=(--box-sensitivity)
        products=(box_rings.csv box_gaps.csv)
        program='Compare 64 and 128 kpc periodic boxes at fixed 0.25 kpc cell width'
        complete=DDO52_BOX_SENSITIVITY_COMPLETE
        suffix=box_force
        ;;
    --external-field)
        options=(--external-field)
        products=(external_field_rings.csv external_field_gaps.csv)
        program='Fixed 64 kpc periodic box and 0.25 kpc cells, uniform Newtonian external field sensitivity'
        complete=DDO52_EXTERNAL_FIELD_COMPLETE
        suffix=external_field
        ;;
    --geometry)
        options=(--geometry /home/kjhan/BackUP/rar/data/littlethings/ddo52)
        products=(geometry_rings.csv geometry_gaps.csv oh2015/sources.json oh2015/hi_structure.csv
                  oh2015/natural_disc_map_code.dat.gz oh2015/robust_disc_map_code.dat.gz)
        program='Same archived stars and 0.25 kpc cells, original and alternative H I geometry'
        complete=DDO52_GEOMETRY_COMPLETE
        suffix=geometry
        ;;
    --baseline)
        options=(--baseline)
        products=(baseline_rings.csv baseline_gaps.csv)
        program='Initial DDO 52 reference predictions in a 64 kpc box on a 256-cubed mesh'
        complete=DDO52_REFERENCE_BASELINE_COMPLETE
        suffix=reference_baseline
        ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 268435456
root=$base/analysis/ddo52_${suffix}_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
printf '%s\n' "$program" \
    'No RAMSES evolution or snapshots. Outputs are small CSV/JSON files.' \
    "free_bytes=$free" > output_policy.txt
git -C "$repo" archive "$revision" provenance/tools provenance/results/ddo52_disc_map_20261203 \
    provenance/results/ddo52_stellar_source_20261203/{summary.json,stellar_annuli.csv} \
    provenance/results/rar_feature_sample_20261203/ddo52_maps.json "${extra[@]}" | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ddo52_force_resolution.py "$root" "${options[@]}" > analysis.log
sha256sum revision.txt output_policy.txt analysis.log "${products[@]}" \
    provenance/results/ddo52_disc_map_20261203/{sources.json,natural_disc_map_code.dat.gz,robust_disc_map_code.dat.gz} \
    provenance/results/ddo52_stellar_source_20261203/summary.json > results.sha256
sha256sum -c --status results.sha256
printf '%s\n' "$complete" > COMPLETE
