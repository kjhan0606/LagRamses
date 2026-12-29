#!/bin/bash
#SBATCH --job-name=rar-iv-field
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_field_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_field_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_field.sbatch)
out=$base/iv_field_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Fixed FIRE-2 particles. No evolution, observations, snapshots or backups." >policy.txt
show tools/iv_field.py >iv_field.py
show tools/g451_contrast.py >g451_contrast.py
show tools/rar_p2_fireenv.py >environment.py
show iv_field_design.md >design.md
ref=$base/rar_fire_donorgas_1797763
cmp "$ref/inputs.sha256" <(show results/rar_fire_donorgas_1797763/inputs.sha256)
grep -Fxq FIRE_DONOR_GAS_VERIFIED "$ref/COMPLETE"
cp "$ref"/{native,reference,stencil}.py .
ln -s "$ref"/m11?.npz .
grep -E '  ((native|reference|stencil)\.py|m11.\.npz)$' "$ref/inputs.sha256" >source.sha256
test "$(wc -l <source.sha256)" == 11
sha256sum --strict --status -c source.sha256
for spec in rar_fire_mwbase_1799890:curves.csv g451_rar_1894064:pair.json; do
    name=${spec#*:}
    dir=${spec%:*}
    show "results/$dir/$name" >"$name"
    show "results/$dir/artifacts.sha256" | awk -v f="$name" '$2==f' |sha256sum --strict --status -c -
done
py=/home/kjhan/miniconda3/bin/python
"$py" -sB g451_contrast.py pair.json --inner .25 .5 --outer 4 8 >g451.json
case "$2" in
    256) hosts=(m11b m11c m11d m11e m11h m11i m11q m11v);;
    384|512) hosts=(m11b);;
    *) exit 1;;
esac
echo "$2 ${hosts[*]}" >targets.txt
sha256sum job.sbatch *.py *.npz policy.txt revision.txt curves.csv pair.json targets.txt source.sha256 design.md >inputs.sha256
"$py" -sB iv_field.py "$2" "${hosts[@]}" >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt source.sha256 inputs.sha256 targets.txt design.md \
    progress.txt summary.json g451.json contrasts.json rings.csv >artifacts.sha256
echo IV_FIELD_VERIFIED >COMPLETE
