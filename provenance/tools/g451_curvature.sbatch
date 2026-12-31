#!/bin/bash
#SBATCH --job-name=rar-g451-curvature
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_curvature_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_curvature_%j.err
# Read the matched gas outputs. No hydro, restart or raw field copies.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
seed=$base/initial_conditions/g451_seed_pair_1801685
parent=$base/analysis/g451_translation_1898963
rev=${1:?source revision}
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_curvature.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
out=$base/analysis/g451_curvature_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq 'G451_TRANSLATION_VERIFIED control' "$parent/COMPLETE"
cmp "$parent/artifacts.sha256" <(show results/g451_translation_1898963/artifacts.sha256)
(cd "$parent"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
(cd "$seed"; sha256sum --strict --status -c "$parent/selected.sha256")
sha256sum "$parent"/{COMPLETE,artifacts.sha256,inputs.sha256,parents.sha256} >parents.sha256
show tools/g451_curvature.py >g451_curvature.py
show g451_curvature.md >plan.md
for f in g451_translation lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages ramses_snapshot_units; do
    show "tools/$f.py" >"$f.py"
    cmp "$f.py" "$parent/$f.py"
done
for f in peak_uniform_force g451_wave_pair; do show "tools/$f.py" >"$f.py"; done
wave=$base/analysis/g451_wave_pair_1890940
cmp "$wave/artifacts.sha256" <(show results/g451_wave_pair_1890940/artifacts.sha256)
(cd "$wave";grep -Fxq G451_WAVE_PAIR_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 seed.sha256)
cmp "$wave/g451_wave_pair.py" g451_wave_pair.py
cp "$wave"/{original.dat,samples.npz,settings.json} .
(cd "$seed/q";grep -F "  wnoise_0008.bin" ../noise.sha256|sha256sum --status --strict -c -)
sha256sum "$wave"/{artifacts.sha256,inputs.sha256,seed.sha256} "$seed/noise.sha256" >>parents.sha256
show results/g451_gravity_control_1802101/gravity.json >gravity.json
cp "$parent"/{parent_cells.csv.gz,reference.json,selection.json,snapshots.txt} .
read -r stage q n <snapshots.txt
[[ $stage == epoch && $q == "$base/runs/g451_epoch_q_1801899/output_00001/data_00001.h5" ]]
[[ $n == "$base/runs/g451_fixed_n_1891724/output_00001/data_00001.h5" ]]
for file in "$q" "$n";do
    [[ -f $file && ! -L $file ]]
    root=$(dirname "$(dirname "$file")")
    (cd "$root"; test -s COMPLETE && test ! -e FAILED || exit 1
     grep -Fq "  ${file#"$root"/}" checkpoint.sha256
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    sha256sum "$root"/{COMPLETE,artifacts.sha256,summary.json,checkpoint.sha256} >>parents.sha256
done
cmp "$base/runs/g451_fixed_n_1891724/artifacts.sha256" <(show results/g451_fixed_n_1891724/artifacts.sha256)
cp "$base/runs/g451_fixed_n_1891724/comparison.json" .
sha256sum job.sbatch revision.txt plan.md *.py *.json samples.npz original.dat parent_cells.csv.gz snapshots.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_curvature.py "$seed" >diagnostics.txt 2>&1 || { cat diagnostics.txt >&2;exit 1; }
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt plan.md g451_curvature.py inputs.sha256 parents.sha256 \
    snapshots.txt diagnostics.txt response.json >artifacts.sha256
echo G451_CURVATURE_VERIFIED >COMPLETE
