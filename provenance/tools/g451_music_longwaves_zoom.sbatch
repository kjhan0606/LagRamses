#!/bin/bash
#SBATCH --job-name=rar-g451-q-long-ic
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_long_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_long_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Specify the committed RAR source revision}
uniform_job=${2:?Specify the accepted uniform-grid job}
[[ $# == 2 && $revision =~ ^[0-9a-f]{40}$ && $uniform_job =~ ^[1-9][0-9]*$ &&
   $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 8 ]]
show(){ git -C "$repo" show "$revision:provenance/$1"; }
cmp "$0" <(show tools/g451_music_longwaves_zoom.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

seed=$base/initial_conditions/g451_l13_ic_pair_1912083
uniform=$base/analysis/g451_music_longwaves_$uniform_job
music=$uniform/MUSIC_longwaves
(cd "$uniform"
 grep -Fxq G451_LONG_WAVE_UNIFORM_IC_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$seed"
 cmp artifacts.sha256 <(show results/g451_l13_ic_pair_1912083/artifacts.sha256)
 cmp noise.sha256 <(show results/g451_l13_ic_pair_1912083/noise.sha256)
 cmp q/music.conf <(show results/g451_l13_ic_pair_1912083/q/music.conf.gz | gzip -dc)
 sha256sum --strict --status -c artifacts.sha256
 cd l; sha256sum --strict --status -c ../noise.sha256)

budget=$((24*1024**3))
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*budget ))
out=$base/initial_conditions/g451_q_long_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" >revision.txt
printf '%s\n' "Generate the z=99 G451 QUMOND L8-L13 gas hierarchy with lambda >= 3.125 comoving Mpc/h." \
    "One L13 GRAFIC hierarchy and an L12 view. No RAMSES evolution, simulation snapshots or backups." \
    "The original extended transfer table, saved phases, normalization and refinement geometry are shared." \
    "Effective input $out/q/music.conf. Estimated GRAFIC output 16.66 GiB, storage allowance $budget bytes, free bytes $free." >policy.txt
cat policy.txt
mkdir q
ln -s "$seed/l" l
cp "$seed/regions.json" "$seed/points.txt" "$seed/noise.sha256" ./
for level in 0008 0009 0010 0011 0012 0013; do
    ln -s "$seed/l/wnoise_$level.bin" "q/wnoise_$level.bin"
done
for name in g451_music_longwaves_zoom g451_music_longwaves g451_grafic_cutoff g451_seed_check \
            zoom_target_grids dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank lcdm_g434_enclosing \
            lcdm_g434_music_replay; do
    show "tools/$name.py" >"$name.py"
done
show results/lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py >audit_trace_coverage.py
show results/qumond_gr_transfer_sampling_1272228/verify_parent_noise.py >verify_parent_noise.py

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 OMP_DYNAMIC=FALSE OMP_PLACES=cores OMP_PROC_BIND=close
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
python=/home/kjhan/miniconda3/bin/python
py(){ env -u LD_LIBRARY_PATH "$python" -sB "$@"; }
py g451_music_longwaves_zoom.py prepare "$seed/q/music.conf" q/music.conf
py - "$uniform/comparison.json" <<'PY'
import json
from pathlib import Path
import sys

report = json.loads(Path(sys.argv[1]).read_text())
assert report["passed"] and report["cutoff_in_box_modes"] == 8 and report["dimensions"] == [256, 256, 256]
PY
sha256sum "$uniform/artifacts.sha256" "$uniform/inputs.sha256" "$music" \
    "$seed/artifacts.sha256" "$seed/q/music.conf" >parents.sha256
sha256sum *.py job.sbatch revision.txt policy.txt q/music.conf points.txt regions.json \
    noise.sha256 parents.sha256 >inputs.sha256

(cd q
 srun --mpi=pmi2 --cpu-bind=cores --cpus-per-task=8 "$music" music.conf >music.log 2>&1
 sha256sum --strict --status -c ../noise.sha256)
grep -Fq 'G451_LONG_WAVE_CUTOFF kmax_hmpc=' q/music.conf_log.txt
grep -Eq 'Density calculation took [0-9.]+s with 8 threads' q/music.log
grep -Eq 'Poisson solver took [0-9.]+s with 1 threads' q/music.log
py g451_seed_check.py q g451 double >q-geometry.json
py g451_music_longwaves_zoom.py audit "$seed/q/ics" "$out/q/ics" "$out/q12" >spectral-check.json
sha256sum q/ics/level_*/ic_* >fields.sha256
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt inputs.sha256 parents.sha256 policy.txt q/{music.log,music.conf_log.txt} \
    q12/init_params.nml q-geometry.json spectral-check.json fields.sha256 >artifacts.sha256
echo G451_LONG_WAVE_ZOOM_FIELDS_MEASURED >COMPLETE
