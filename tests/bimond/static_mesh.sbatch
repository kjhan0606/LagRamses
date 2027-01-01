#!/bin/bash
#SBATCH --job-name=rar-bimond-static-mesh
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_static_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_static_mesh_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load gnu13
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
camb=$project/code/lagCAMB
rev=$1
lag=18836f6a3b4b973606e04c5df229b0aa53bfc5f0
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(git -C "$repo" show "$rev:tests/bimond/static_mesh.sbatch")
out=$base/analysis/bimond_static_mesh_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$rev" "$lag" >revisions.txt
printf '%s\n' 'Frozen linear source and acceleration fields in memory only. No evolution, snapshots or backups.' >policy.txt
cp "$0" job.sbatch
for f in chart_cells.py static_mesh.py;do git -C "$repo" show "$rev:tests/bimond/$f" > "$f"; done
git -C "$repo" show "$rev:patch/lagRamses/bimond_chart_fields.f90" >bimond_chart_fields.f90
git -C "$camb" show "$lag:camb/bimond_plane.py" >bimond_plane.py
archive=fortran/tests/bimond_validation_2026-11-07
git -C "$camb" show "$lag:$archive/kinetic_crossing_1779696/case_00.json" >case_00.json
git -C "$camb" show "$lag:$archive/static_response_1782042/static_response.json" >static_response.json
sha256sum --strict --status -c <<'DIGEST'
c782f3d7b242ced2f5b441bd71c4ce4cd68e38faf98d599b155b8d41949fbcdf  case_00.json
87f6d24fefebc5ef2c049ceec15ac4b836192b1963a219fb538b67c56e20c407  static_response.json
DIGEST
gfortran --version >compiler.txt
gfortran -std=f2008 -O2 -fcheck=all -shared -fPIC bimond_chart_fields.f90 -o chart.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
sha256sum job.sbatch policy.txt compiler.txt revisions.txt *.py *.f90 chart.so case_00.json static_response.json >inputs.sha256
"$py" -IsB static_mesh.py 32 64 >small.json &
small=$!
high_status=0
"$py" -IsB static_mesh.py 128 >large.json || high_status=$?
small_status=0
wait "$small" || small_status=$?
(( small_status == 0 && high_status == 0 ))
"$py" -IsB - <<'PY' >comparison.json
import json
import math
from pathlib import Path
rows = json.loads(Path("small.json").read_text()) + json.loads(Path("large.json").read_text())
assert [r["n"] for r in rows] == [32,64,128]
assert all(r["common"][0]<0<r["common"][1] for r in rows)
order = [[math.log2(l["nearest_face"][j]["relative_rms"]/r["nearest_face"][j]["relative_rms"])
          for j in range(2)] for l,r in zip(rows,rows[1:])]
assert min(order[-1])>1.8
print(json.dumps(dict(grids=rows,orders=order),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum revisions.txt compiler.txt job.sbatch policy.txt inputs.sha256 small.json large.json comparison.json >artifacts.sha256
echo BIMOND_STATIC_MESH_VERIFIED >COMPLETE
