#!/bin/bash
#SBATCH --job-name=rar-g451-l13-ic-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=384G
#SBATCH --time=10:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
phase_job=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ && $phase_job =~ ^[1-9][0-9]*$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_l13_ic.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

geometry=$base/analysis/g451_l13_geometry_1911342
phase=$base/analysis/g451_noise_prefix_$phase_job
seed=$base/initial_conditions/g451_seed_pair_1801685
generator=$base/initial_conditions/qumond_g434_zoom_ic_1762920
music=$generator/build/MUSIC
(cd "$geometry"; grep -Fxq G451_L13_GEOMETRY_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show results/g451_l13_geometry_1911342/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 parents.sha256)
(cd "$phase"; grep -Fxq G451_NOISE_PREFIX_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 parents.sha256
 cmp candidate/music.conf "$geometry/l/music.conf"
 cmp reference/music.conf "$seed/l/music.conf")
(cd "$generator"
 show results/qumond_g434_ic_1763070/generation.sha256 | grep '1762920/inputs.sha256$' | sha256sum --strict --status -c -
 grep -F '  build/MUSIC' inputs.sha256 | sha256sum --strict --status -c -)
cmp "$phase/music_revision.txt" "$generator/music_revision.txt"

budget=$((256*1024**3))
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*budget ))
out=$base/initial_conditions/g451_l13_ic_pair_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$generator/music_revision.txt" .
mkdir l q
for model in l q; do cp "$geometry/$model/music.conf" "$model/"; done
cp "$geometry/points.txt" .
cp "$phase/comparison.json" phase_prefix.json
printf '%s\n' "G451 L13 paired z=99 GRAFIC initial conditions. Shared L8-L13 noise. No RAMSES evolution, snapshots or backups." \
    "Temporary and persistent storage allowance $budget bytes. Free bytes $free." \
    "Effective inputs $out/l/music.conf and $out/q/music.conf." >policy.txt
cat policy.txt
for name in g451_seed_check test_g451_seed_check zoom_target_grids dwarf_zoom_regions \
            dwarf_enclosure rar_dwarf_rank lcdm_g434_enclosing lcdm_g434_music_replay; do
    show "tools/$name.py" >"$name.py"
done
show results/lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py >audit_trace_coverage.py
show results/qumond_gr_transfer_sampling_1272228/verify_parent_noise.py >verify_parent_noise.py

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
py - "$geometry/geometry.json" <<'PY'
import json
from pathlib import Path
import sys

geometry = json.loads(Path(sys.argv[1]).read_text())
prefix = json.loads(Path('phase_prefix.json').read_text())
assert geometry['geometry']['poisson'][-1][0] == 13
assert prefix['8']['identical_cells'] == prefix['8']['shared_cells']
Path('regions.json').write_text(json.dumps(dict(g451=geometry['geometry']), indent=2)+'\n')
PY
py -m unittest -v test_g451_seed_check >tests.log 2>&1
sha256sum "$geometry/artifacts.sha256" "$phase/artifacts.sha256" "$music" >parents.sha256
sha256sum *.py job.sbatch revision.txt music_revision.txt policy.txt parents.sha256 \
    points.txt phase_prefix.json regions.json l/music.conf q/music.conf >inputs.sha256

for model in l q; do
    if [[ $model == q ]]; then
        for lev in 0008 0009 0010 0011 0012 0013;do
            ln -s "$out/l/wnoise_$lev.bin" "q/wnoise_$lev.bin"
        done
        (cd q; sha256sum --strict --status -c ../noise.sha256)
    fi
    (cd "$model"; srun --mpi=pmi2 --cpu-bind=cores "$music" music.conf >music.log 2>&1)
    py g451_seed_check.py "$model" g451 double >"$model.json"
    if [[ $model == l ]]; then
        (cd l; sha256sum wnoise_{0008,0009,0010,0011,0012,0013}.bin) >noise.sha256
    fi
done
(cd q; sha256sum --strict --status -c ../noise.sha256)
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum l/ics/level_*/ic_* q/ics/level_*/ic_* >fields.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 fields.sha256 noise.sha256 \
    phase.json l.json q.json tests.log l/music.log q/music.log >artifacts.sha256
echo G451_L13_IC_PAIR_VERIFIED >COMPLETE
