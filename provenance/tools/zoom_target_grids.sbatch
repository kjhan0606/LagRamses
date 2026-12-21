#!/bin/bash
#SBATCH --job-name=rar-six-grids
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_target_grids_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_target_grids_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
initial=$base/initial_conditions
rev=$1
prepare=prepare
case ${2:-reference} in
 reference) ;;
 boxes) prepare=prepare-boxes ;;
 *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_target_grids.sbatch)
out=$base/analysis/zoom_target_grids_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
targets=$base/analysis/target_overlap_1801612
lcdm=$initial/lcdm_g434_enclosing_z99_1746560
qumond=$initial/qumond_g434_zoom_ic_1762920
audit=$initial/qumond_g434_zoom_ic_1763070
parent=$initial/qumond_g434_zoom_ic_1762884
(cd "$targets"; cmp artifacts.sha256 <(show results/target_overlap_1801612/artifacts.sha256); sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$audit"; grep -Fxq GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED COMPLETE; cmp generation.sha256 <(show results/qumond_g434_ic_1763070/generation.sha256); sha256sum --strict --status -c generation.sha256)
(cd "$qumond"; grep -E '  (zoom/g434/music.conf|transfer_z99.dat|build/MUSIC)$' inputs.sha256 | sha256sum -c --strict --status; cmp "$parent/build/MUSIC" build/MUSIC)
(cd "$lcdm"; grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE COMPLETE; grep -E '  (200/transfer_z99.dat|g434/music.conf)$' artifacts.sha256 | sha256sum --strict --status -c -)
test "$(git -C "$parent/source" rev-parse HEAD)" = "$(cat "$audit/music_revision.txt")"
cmp "$parent/source/src/main.cc" <(git -C "$parent/source" show HEAD:src/main.cc)
for name in zoom_target_grids dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank; do show "tools/$name.py" > "$name.py"; done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -sB zoom_target_grids.py "$prepare" "$targets" "$lcdm" "$qumond"
"$py" -sB zoom_target_grids.py build "$parent" >build.log 2>&1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for d in historical g*/{l,q}; do
    (cd "$d"; srun --ntasks=1 --mpi=pmi2 "$out/native_geometry" music.conf >stdout.txt 2>&1; grep -Fq RAR_GEOMETRY_COMPLETE music.conf_log.txt
     test ! -e ics; ! compgen -G 'wnoise_*.bin' >/dev/null)
done
"$py" -sB zoom_target_grids.py report "$qumond/zoom/g434/music.conf_log.txt" >summary.json
if [[ $prepare == prepare-boxes ]]; then
    show results/zoom_target_grids_1801667/summary.json >reference.json
    "$py" -sB - <<'PYTHON'
import json, math
from pathlib import Path
old, new = (json.loads(Path(f).read_text()) for f in ("reference.json","summary.json"))
assert new.keys() == old.keys()
for target in new:
    if target not in ("g487","g1059"):
        assert new[target] == old[target]
        continue
    for model in ("l", "q"):
        from zoom_target_grids import config
        assert config(Path(target)/model/"music.conf")["setup"]["region"]=="box"
    for geometry in ("poisson","convolution"):
        before, after = [grid[target][geometry][-1][2] for grid in (old,new)]
        print(target, geometry, before, after, "volume ratio", math.prod(after)/math.prod(before))
PYTHON
fi
sha256sum "$targets"/{inputs,artifacts}.sha256 "$audit"/generation.sha256 "$lcdm"/artifacts.sha256 "$qumond"/inputs.sha256 geometry.cc geometry.o native_geometry >inputs.sha256
for d in g*/{l,q}; do name=${d/\//_}; cp "$d/music.conf" "$name.conf"; done
sha256sum *.conf revision.txt job.sbatch *.py inputs.sha256 summary.json historical_counts.json >artifacts.sha256
echo SIX_PAIRED_NATIVE_GRIDS_VERIFIED >COMPLETE
