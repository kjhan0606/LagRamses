#!/bin/bash
#SBATCH --job-name=rar-g451-rar-epoch
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_epoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_epoch_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
rev=$1
pair=$2
parent_rev=$3
[[ $# == 3 && $rev =~ ^[a-f0-9]{40}$ && $pair =~ ^[1-9][0-9]*$ && $parent_rev =~ ^[a-f0-9]{40}$ ]]
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/g451_rar_epoch_$SLURM_JOB_ID
src=$base/analysis/g451_pair_update_$pair
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_rar_epoch.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test ! -e "$src/FAILED"
grep -Fxq "$parent_rev" "$src/revision.txt"
cmp "$src/job.sbatch" <(git -C "$repo" show "$parent_rev:provenance/tools/g451_pair_update.sbatch")
(cd "$src";sha256sum --strict --status -c artifacts.sha256 sources.sha256)
read -r stage l q extra <"$src/snapshots.txt"
[[ -z "$extra" && $stage =~ ^(step621|z[0-9]+)$ ]]
grep -Fxq "G451_PAIR_VERIFIED $stage" "$src/COMPLETE"
marker=STEP621
if [[ $stage != step621 ]];then marker=${stage^^};fi
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing snapshots. Save compact RAR tables. No new RAMSES snapshots or backups.' >output_policy.txt
cp "$src"/{report.json,snapshots.txt} .
sha256sum "$src"/{artifacts.sha256,sources.sha256,COMPLETE,report.json,snapshots.txt} >parents.sha256
for model in l q;do
    path=${!model}
    stem="$base/runs/g451_${stage}_${model}_"
    [[ $path == "$stem"* && -f $path && ! -L $path ]]
    suffix=${path#"$stem"}
    [[ "$suffix" =~ ^[1-9][0-9]*/output_([0-9]{5})/data_([0-9]{5})[.]h5$ ]]
    [[ ${BASH_REMATCH[1]} == ${BASH_REMATCH[2]} ]]
    dir=$(dirname "$(dirname "$path")")
    grep -Fxq "G451_${marker}_VERIFIED $model" "$dir/COMPLETE"
    for f in summary.json artifacts.sha256 checkpoint.sha256;do
        grep -Fxq "$(sha256sum "$dir/$f")" "$src/sources.sha256"
    done
    (cd "$dir"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
     grep -Fq "  ${path#"$dir"/}" checkpoint.sha256)
    sha256sum "$dir"/{COMPLETE,artifacts.sha256,checkpoint.sha256,summary.json} >>parents.sha256
done
for f in g451_rar_epoch test_g451_rar_epoch g451_radial_purity test_g451_radial_purity test_g451_original_rings \
         g451_rotation_extent g451_rar test_g451_rar rar_zoom_matched_rar \
         rar_zoom_force_convergence test_zoom_baryon_ring analyze_qumond_spherical_reference \
         rar_zoom_source rar_zoom_ring_forces rar_zoom_gas_rotation zoom_stellar_groups \
         g451_equal_acceleration test_g451_equal_acceleration g451_rotation_shape test_g451_rotation_shape \
         g451_l13_history test_g451_projection_chain g451_epoch_contrasts test_g451_epoch_contrasts \
         g451_sky_rotation test_g451_sky_rotation g451_galaxy_figure \
         ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49;do
    show "tools/$f.py" >"$f.py"
done
py=/home/kjhan/miniconda3/bin/python
export TMPDIR="$out"
export MPLCONFIGDIR="$out/matplotlib" MPLBACKEND=Agg
sha256sum job.sbatch revision.txt output_policy.txt *.py report.json snapshots.txt parents.sha256 >inputs.sha256
"$py" -sB -m unittest -v test_zoom_baryon_ring test_g451_rar test_g451_rar_epoch test_g451_sky_rotation \
    test_g451_epoch_contrasts test_g451_equal_acceleration test_g451_rotation_shape \
    test_g451_radial_purity test_g451_original_rings >tests.txt 2>&1
"$py" -sB g451_rar_epoch.py snapshots.txt report.json >pair.json
if "$py" -sB g451_sky_rotation.py snapshots.txt pair.json >projected_rotation.work 2>projected_rotation.err; then
    mv projected_rotation.work projected_rotation.json
else
    echo 'G451 projected rotation failed. See projected_rotation.err.' >&2
    echo '{"status":"failed","diagnostic":"projected_rotation.err"}' >projected_rotation.json
fi
"$py" -sB g451_epoch_contrasts.py pair.json projected_rotation.json >epoch_contrasts.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt output_policy.txt inputs.sha256 parents.sha256 snapshots.txt tests.txt pair.json projected_rotation.json projected_rotation.err epoch_contrasts.json >artifacts.sha256
echo "G451_RAR_EPOCH_VERIFIED $stage" >COMPLETE
