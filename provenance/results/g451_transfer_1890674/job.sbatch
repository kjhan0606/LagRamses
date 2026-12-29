#!/bin/bash
#SBATCH --job-name=rar-g451-transfer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_transfer_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_transfer.sbatch)
seed=$base/initial_conditions/g451_seed_pair_1801685
out=$base/analysis/g451_transfer_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_transfer g451_matched_density g451_birth_conditions ramses_snapshot_units \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density; do
    show "tools/$f.py" >"$f.py"
done
for pair in g451_region_history_1860287/parent_cells.csv.gz g451_matched_density_1890562/matched.json; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --status --strict -c -
done
show results/qumond_z99_l13_transfer_1767533/fine_tighter/samples.npz >samples.npz
show results/qumond_z99_l13_transfer_1767533/archive.sha256 |sed -n 's#  fine_tighter/samples.npz$#  samples.npz#p' |sha256sum --status --strict -c -
show results/g451_trace_ic_models_1802002/seed.sha256 >seed.sha256
sha256sum --strict --status -c seed.sha256
(cd "$seed"
 sha256sum --status --strict -c artifacts.sha256 inputs.sha256
 grep -E '  [lq]/ics/level_(008/ic_deltab|012/ic_(deltab|refmap))$' fields.sha256 >"$out/selected.sha256"
 test "$(wc -l <"$out/selected.sha256")" = 6
 sha256sum --status --strict -c "$out/selected.sha256"
 test l/wnoise_0008.bin -ef q/wnoise_0008.bin
 grep -F '  wnoise_0008.bin' noise.sha256 | (cd l; sha256sum --status --strict -c -))
for m in l q; do
    src=$(sed -n 's/^transfer_file = //p' "$seed/$m/music.conf")
    grep -Fxq "$(sha256sum "$src")" "$seed/inputs.sha256"
    cp "$src" "$m.dat"
    grep -Fq 'cosmology/pnorm = 3.02318319258e-11' "$seed/$m/music.conf_log.txt"
    grep -Fxq 'nspec = 0.965' "$seed/$m/music.conf"
done
sha256sum *.py *.dat *.npz matched.json parent_cells.csv.gz selected.sha256 seed.sha256 job.sbatch revision.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_transfer.py "$seed"
sha256sum --strict --status -c inputs.sha256 seed.sha256
sha256sum job.sbatch revision.txt inputs.sha256 seed.sha256 selected.sha256 predictions.json >artifacts.sha256
echo G451_TRANSFER_VERIFIED >COMPLETE
