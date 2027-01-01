#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-cdm-z86
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_cdm_z86_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_cdm_z86_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
wave=$base/runs/fdm_g434_parent_restart_1767746
cdm=$base/runs/lcdm_g434_fullphysics_epoch_1767665
hjm=$base/runs/fdm_g434_parent_restart_1768465
fdm_ic=$base/initial_conditions/fdm_g434_parent_ic_1767429
cdm_ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
script=provenance/tools/fdm_g434_cdm_z86

cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
grep -Fxq FDM_GROUP434_Z86_RESTART_MEASURED "$wave/COMPLETE"
grep -Fxq FDM_GROUP434_Z86_RESTART_MEASURED "$hjm/COMPLETE"
grep -Fxq LCDM_G434_FULLPHYSICS_MATCHED_EPOCH_VERIFIED "$cdm/COMPLETE"
test "$(readlink -e "$cdm/ic8")" = "$base/runs/lcdm_g434_twelve_from_1752802/zoom/ic8"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456

root=$base/analysis/fdm_g434_cdm_z86_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
for name in fdm_g434_cdm_z86 fdm_timestep_convergence rar_zoom_source analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
printf '%s\n' 'Read-only common-epoch comparison. Products are compact JSON, manifests and logs.' > output_policy.txt

grep '  g434/wnoise_0008.bin$' "$fdm_ic/reference.sha256" > parent_noise.sha256
grep -Fxqf parent_noise.sha256 "$cdm_ic/reference_noise.sha256"
(cd "$cdm_ic"; sha256sum --strict --status -c "$root/parent_noise.sha256")

# Check only the products read here. The HJM raw dump was removed after archiving the comparison.
for target in "$wave:output_00002" "$cdm:output_00001"; do
    arm=${target%:*}
    output=${target#*:}
    number=${output#output_}
    awk -v dir="$arm" -v snap="$output/data_$number.h5" -v info="$output/info_$number.txt" \
        '$2==snap || $2==info {print $1"  "dir"/"$2; ++n} END {exit n!=2}' "$arm/artifacts.sha256"
done > sources.sha256
awk -v dir="$hjm" '$2=="comparison.json" {print $1"  "dir"/"$2; ++n} END {exit n!=1}' \
    "$hjm/artifacts.sha256" >> sources.sha256
sha256sum --strict -c sources.sha256 > source_checks.txt
sha256sum *.py job.sbatch revision.txt output_policy.txt sources.sha256 source_checks.txt parent_noise.sha256 \
    "$wave/output_00002/dm_run_provenance_00002.txt" > inputs.sha256

export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_cdm_z86.py \
    "$wave/output_00002/data_00002.h5" "$cdm/output_00001/data_00001.h5" "$hjm/comparison.json" > comparison.json
sha256sum --strict --status -c inputs.sha256
sha256sum comparison.json inputs.sha256 > artifacts.sha256
echo FDM_G434_CDM_Z86_COMPARED > COMPLETE
