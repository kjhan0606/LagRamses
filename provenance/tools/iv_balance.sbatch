#!/bin/bash
#SBATCH --job-name=rar-iv-balance
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=18G
#SBATCH --time=00:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_balance_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_balance_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_balance.sbatch)
src=$base/runs/iv_equilibrium_1894890
grep -Fxq IV_EQUILIBRIUM_FIRST_VERIFIED "$src/COMPLETE"
test ! -e "$src/FAILED"
cmp "$src/job.sbatch" <(show tools/iv_equilibrium.sbatch)
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/analysis/iv_balance_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Measure mean internal acceleration on fixed 20 kpc source. No hydro, snapshots or backups." >policy.txt
cmp "$src/artifacts.sha256" <(show results/iv_equilibrium_1894890/artifacts.sha256)
show results/iv_box_1894916/box20.json >box20.json
show results/iv_box_1894916/artifacts.sha256 |grep '  box20.json$'|sha256sum --strict --status -c -
cp "$src/seed.json" .
cp "$src"/star_profile_code.dat .
cp "$src/artifacts.sha256" parent.sha256
for m in weak strong; do ln -s "$src/$m" .; done
for tool in iv_balance iv_box iv_equilibrium iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
    if [[ -f "$src/$tool.py" ]]; then cmp "$tool.py" "$src/$tool.py"; fi
done
sha256sum *.py *.txt job.sbatch *.dat parent.sha256 box20.json seed.json weak/ic/ic_d >inputs.sha256
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export IV_DISC_MESH=128 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB iv_balance.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt parent.sha256 inputs.sha256 forces.csv delta{128,256,512}.json summary.json >artifacts.sha256
echo IV_BALANCE_VERIFIED >COMPLETE
