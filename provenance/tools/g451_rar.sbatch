#!/bin/bash
#SBATCH --job-name=rar-g451-rar
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rar_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_rar.sbatch)
out=$base/analysis/g451_rar_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
trap 'echo "$LINENO" >FAILED' ERR
echo "Synthetic reader tests and matched G451 inventory. No evolution, new RAMSES outputs or backups." >policy.txt
for f in g451_rar test_g451_rar rar_zoom_matched_rar rar_zoom_force_convergence \
    test_zoom_baryon_ring analyze_qumond_spherical_reference rar_zoom_source \
    rar_zoom_ring_forces rar_zoom_gas_rotation zoom_stellar_groups \
    ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
    show "tools/$f.py" >"$f.py"
done
py=/home/kjhan/miniconda3/bin/python
export TMPDIR="$out"
"$py" -sB -m unittest -v test_zoom_baryon_ring test_g451_rar >tests.log 2>&1
show results/g451_expansion_1884603/snapshots.txt >snapshots.txt
show results/g451_expansion_1884603/sources.sha256 >sources.sha256
show results/g451_expansion_1884603/artifacts.sha256 | grep -E '  (sources.sha256|snapshots.txt)$' | sha256sum --strict --status -c -
grep '/runs/g451_extend_' sources.sha256 >matched.sha256
test "$(wc -l <matched.sha256)" -eq 10
sha256sum --strict --status -c matched.sha256
read -r epoch l q < <(grep '^extend ' snapshots.txt)
for model in l q; do
    path=${!model}
    dir=$(dirname "$(dirname "$path")")
    [[ "$path" == "$base"/runs/g451_extend_"$model"_*/output_00003/data_00003.h5 ]]
    (cd "$dir"
     grep -Fxq "G451_EXTENDED_VERIFIED $model" COMPLETE
     grep -Fq '  output_00003/data_00003.h5' checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256 artifacts.sha256)
    sha256sum "$dir/output_00003/info_00003.txt" >>units.sha256
done
sha256sum *.py job.sbatch revision.txt policy.txt snapshots.txt sources.sha256 matched.sha256 units.sha256 >inputs.sha256
"$py" -sB g451_rar.py --l "$l" --q "$q" --grid 12 128 --link 1 --min-stars 2 \
    --radii .25 .5 1 2 4 8 >pair.json
"$py" -sB - "$l" "$q" <<'PY' >check.log
import json,sys
from pathlib import Path
result=json.loads(Path("pair.json").read_text())
assert not result["common_streaming_rings"]
for model,p in zip(("l","q"),sys.argv[1:],strict=True):
    state=json.loads((Path(p).parents[1]/"summary.json").read_text())
    row=result["models"][model]
    assert state["model"]==model and state["active_stars"]==row["stars"]==0
    assert row["cdm_records"]==state["particles"] and row["status"]=="no_stars"
    assert not row["rings"] and abs(result["aexp"]-state["aexp"])<1.e-12
    print(model,row["status"],row["cdm_records"])
PY
sha256sum --strict --status -c inputs.sha256 matched.sha256 units.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 matched.sha256 units.sha256 \
    snapshots.txt tests.log pair.json check.log >artifacts.sha256
echo G451_RAR_VERIFIED >COMPLETE
