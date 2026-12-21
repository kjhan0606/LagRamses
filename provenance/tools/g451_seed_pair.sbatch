#!/bin/bash
#SBATCH --job-name=rar-g451-ic-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=160G
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
initial=$base/initial_conditions
rev=${1:?source revision}
target=${2:-g451}
mode=${3:-pair}
[[ $mode == pair || $mode == inputs ]]
precision=double
templates=results/zoom_target_grids_1801667
case "$target" in
    g434) points=results/lcdm_photometric_zoom_1578501/points_g434.txt; budget=64 ;;
    g451) points=results/lcdm_photometric_zoom_1578501/points_g451.txt; budget=40 ;;
    g470) points=results/ngc1744_parent_1758264/products/points_g470.txt; budget=64 ;;
    g1059)
        points=results/ddo47_trace_1756700/products/points_g1059.txt
        templates=results/zoom_target_grids_1802267
        budget=160 ;;
    g487|g503)
        points=points_$target.txt
        precision=single
        templates=results/zoom_target_grids_1802267
        if [[ $target == g487 ]]; then budget=220; else budget=275; fi ;;
    *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_seed_pair.sbatch)
out=$initial/${target}_seed_pair_$SLURM_JOB_ID
if [[ $mode == inputs ]]; then out=$base/analysis/${target}_seed_inputs_$SLURM_JOB_ID; fi
free=$(df -B1 --output=avail "$initial"|tail -1)
if [[ $mode == pair ]]; then (( free > (budget+24)*1024**3 )); fi
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
echo "Mode $mode, writer precision $precision. One planned z=99 IC pair, no evolution, snapshots or backups. ${target^^} shared L8-L12 noise and two GRAFIC field sets. Working budget $budget GiB. Free bytes $free. Inputs $out/{l,q}/music.conf." >policy.txt
show "$templates/summary.json" >regions.json
if [[ $precision == single ]]; then
    trace=$base/analysis/lcdm_ngc7793_shared_anchor_trace_1768651
    cp "$trace/$points" points.txt
    show results/ngc7793_parent_trace_1768651/results.sha256 | awk -v name="$points" '$2==name{print $1 "  points.txt"}' | sha256sum --strict --status -c -
else
    show "$points" >points.txt
fi
show results/target_overlap_1801612/targets.csv >targets.csv
bin=$initial/qumond_g434_zoom_ic_1762920/build/MUSIC
qseed=$initial/qumond_g434_zoom_ic_1762920
lcdm=$initial/lcdm_g434_enclosing_z99_1746560
(cd "$qseed"; show results/qumond_g434_ic_1763070/generation.sha256 | grep '1762920/inputs.sha256$' |sha256sum --strict --status -c -; grep -E '  (build/MUSIC|transfer_z99.dat)$' inputs.sha256|sha256sum --strict --status -c -)
(cd "$lcdm"; grep '  200/transfer_z99.dat$' artifacts.sha256|sha256sum --strict --status -c -; grep '  g434/wnoise_0008.bin$' reference_noise.sha256|sha256sum --strict --status -c -)
if [[ $precision == single ]]; then
    trial=$base/analysis/zoom_ic_precision_1802438
    (cd "$trial"; cmp inputs.sha256 <(show results/zoom_ic_precision_1802438/inputs.sha256)
     grep '  build/MUSIC$' inputs.sha256 | sha256sum --strict --status -c -)
    bin=$trial/build/MUSIC
fi
for name in g451_seed_check zoom_target_grids dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank lcdm_g434_enclosing lcdm_g434_music_replay; do show "tools/$name.py" >"$name.py"; done
show results/lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py >audit_trace_coverage.py
show results/qumond_gr_transfer_sampling_1272228/verify_parent_noise.py >verify_parent_noise.py
mkdir l q
for model in l q; do show "$templates/${target}_$model.conf" >"$model/music.conf"; done
sha256sum *.py "$bin" regions.json points.txt targets.csv {l,q}/music.conf "$lcdm/200/transfer_z99.dat" "$qseed/transfer_z99.dat" >inputs.sha256
if [[ $precision == single || $mode == inputs ]]; then
    show tools/zoom_seed_inputs.py >zoom_seed_inputs.py
    /home/kjhan/miniconda3/bin/python -IsB zoom_seed_inputs.py "$target" >target_check.txt
    sha256sum zoom_seed_inputs.py target_check.txt >>inputs.sha256
fi
if [[ $mode == inputs ]]; then
    sha256sum --strict --status -c inputs.sha256
    sha256sum revision.txt job.sbatch policy.txt inputs.sha256 >artifacts.sha256
    echo "${target^^}_SEED_INPUTS_VERIFIED" >COMPLETE
    exit 0
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
for model in l q; do
    if [[ $model == q ]]; then
        (cd l; sha256sum wnoise_{0008,0009,0010,0011,0012}.bin) >noise.sha256
        for level in 0008 0009 0010 0011 0012; do ln -s "$out/l/wnoise_$level.bin" "q/wnoise_$level.bin"; done
        (cd q; sha256sum --strict --status -c ../noise.sha256)
    fi
    (cd "$model"; srun --mpi=pmi2 --cpu-bind=cores "$bin" music.conf >music.log 2>&1)
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB g451_seed_check.py "$model" "$target" "$precision" >"$model.json"
done
(cd q; sha256sum --strict --status -c ../noise.sha256)
sha256sum --strict --status -c inputs.sha256
sha256sum {l,q}/ics/level_*/ic_* >fields.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 fields.sha256 noise.sha256 phase.json l.json q.json >artifacts.sha256
echo "${target^^}_SHARED_NOISE_Z99_PAIR_VERIFIED" >COMPLETE
