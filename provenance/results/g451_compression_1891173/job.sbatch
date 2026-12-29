#!/bin/bash
#SBATCH --job-name=rar-g451-div
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=7G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_compression_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_compression_%j.err
set -Eeuo pipefail
umask 077
module purge
ulimit -c 0
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_compression.sbatch)
seed=$base/initial_conditions/g451_seed_pair_1801685
out=$base/analysis/g451_compression_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base"|tail -1)
((free>2*1024**3))
mkdir "$out"; cd "$out"
echo "G451 at z=99 to z=48.982. Read initial fields and seven existing checkpoints. Compact summary only, 0 snapshots and backups. Free bytes $free." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_compression g451_wave_pair lcdm_g434_trace_density ramses_snapshot_units zoom_paired_ages lcdm_g205_spatial_refinement_z49; do
    show "tools/$f.py" >"$f.py"
done
for p in samples.npz settings.json; do
    show results/qumond_z99_l13_transfer_1767533/fine_tighter/"$p" >"$p"
    show results/qumond_z99_l13_transfer_1767533/archive.sha256 | sed -n "s#  fine_tighter/$p\$#  $p#p" |sha256sum --status --strict -c -
done
show results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
show results/g451_region_history_1860287/artifacts.sha256 |grep -F '  parent_cells.csv.gz' |sha256sum --status --strict -c -
show results/g451_trace_ic_models_1802002/seed.sha256 >seed.sha256
sha256sum --strict --status -c seed.sha256
(cd "$seed"
 sha256sum --status --strict -c artifacts.sha256 inputs.sha256
 grep -E '  [lq]/ics/level_012/ic_(refmap|deltab|velb[xyz])$' fields.sha256 >"$out/selected.sha256"
 test "$(wc -l <"$out/selected.sha256")" = 10
 sha256sum --status --strict -c "$out/selected.sha256"
 test l/wnoise_0008.bin -ef q/wnoise_0008.bin
 grep -F '  wnoise_0008.bin' noise.sha256 | (cd q; sha256sum --status --strict -c -)
 grep -Fq 'cosmology/vfact = 241.915681768' q/music.conf_log.txt
 grep -Fxq 'grafic_gas_only = yes' q/music.conf
 grep -Fxq 'nspec = 0.965' q/music.conf
 grep -Fq 'cosmology/pnorm = 3.02318319258e-11' q/music.conf_log.txt
 src=$(sed -n 's/^transfer_file = //p' q/music.conf)
 grep -Fxq "$(sha256sum "$src")" inputs.sha256
 cp "$src" "$out/original.dat")
prior=results/g451_matched_density_1890562
for f in snapshots.txt matched.json sources.sha256; do
    show "$prior/$f" >"$f"
    show "$prior/artifacts.sha256" |grep -F "  $f" |sha256sum --status --strict -c -
done
sha256sum --strict --status -c sources.sha256
while read -r stage l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only ]]; then continue; fi
        [[ $p == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"
         test -f COMPLETE
         test ! -e FAILED
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$(dirname "$p")"/info_*.txt >>units.sha256
    done
done <snapshots.txt
test "$(wc -l <units.sha256)" = 7
sha256sum *.py original.dat samples.npz settings.json matched.json parent_cells.csv.gz selected.sha256 seed.sha256 job.sbatch revision.txt snapshots.txt sources.sha256 units.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_compression.py "$seed"
sha256sum --strict --status -c inputs.sha256 seed.sha256 sources.sha256 units.sha256
sha256sum job.sbatch revision.txt inputs.sha256 seed.sha256 selected.sha256 policy.txt snapshots.txt sources.sha256 units.sha256 compression.json >artifacts.sha256
echo G451_COMPRESSION_VERIFIED >COMPLETE
