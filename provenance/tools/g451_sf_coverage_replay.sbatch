#!/bin/bash
#SBATCH --job-name=rar-g451-sf-coverage-replay
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_sf_coverage_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_sf_coverage_replay_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_sf_coverage_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_sf_coverage_replay_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
for name in g451_region_history g451_sf_coverage g451_birth_conditions \
    ramses_snapshot_units zoom_inner_spin zoom_paired_ages lcdm_g434_trace_density \
    lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done
stage(){
    local origin=$1 name=$2
    cp -- "$base/analysis/$origin/$name" "$name"
    show "results/$origin/artifacts.sha256" | awk -v name="$name" '$2 == name' |
        sha256sum --strict --status -c -
}
for name in origins.csv.gz membership.csv history.csv; do
    stage g451_region_history_1860287 "$name"
done
stage g451_sf_coverage_1884299 coverage.json
stage g451_sf_coverage_1884299 snapshots.txt
: >parents.sha256
while read -r epoch left right; do
    for data in "$left" "$right"; do
        if [[ $data == q_only ]]; then continue; fi
        run=$(dirname "$(dirname "$data")")
        [[ $data == "$base"/runs/g451_"$epoch"_*/output_*/data_*.h5 && -f $data && ! -L $data ]]
        (cd "$run"; test ! -e FAILED; test -s COMPLETE
         awk -v data="${data#"$run"/}" '$2 == data { found++ } END { exit found != 1 }' checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
         awk '$2 == "effective.nml"' inputs.sha256 | sha256sum --strict --status -c -)
        sha256sum "$run"/{COMPLETE,artifacts.sha256,checkpoint.sha256,summary.json,effective.nml} >>parents.sha256
    done
done <snapshots.txt
sha256sum job.sbatch revision.txt *.py origins.csv.gz membership.csv history.csv \
    coverage.json snapshots.txt parents.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB - <<'PY'
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from g451_region_history import measure, registration


def compare(current, expected):
    if isinstance(expected, dict):
        assert current.keys() == expected.keys()
        for key, value in expected.items():
            compare(current[key], value)
    elif isinstance(expected, float):
        np.testing.assert_allclose(current, expected, rtol=1.e-11, atol=0)
    else:
        assert current == expected


ids, xyz, masks, _ = registration()
lookup = np.full((256,) * 3, -1, dtype=np.int32)
lookup[tuple(xyz.T)] = np.arange(len(ids))
expected = json.loads(Path("coverage.json").read_text())


def scan(case):
    epoch, model, path = case
    _, _, row = measure(Path(path), model, ids, masks, lookup, coverage_ic_level=12)
    result = row["birth_coverage"]
    compare(result, expected[epoch][model])
    return epoch, model, result


cases = []
for line in Path("snapshots.txt").read_text().splitlines():
    epoch, left, right = line.split()
    cases.extend((epoch, model, path) for model, path in (("l", left), ("q", right)) if path != "q_only")
actual = {}
with ThreadPoolExecutor(max_workers=2) as pool:
    for epoch, model, result in pool.map(scan, cases):
        actual.setdefault(epoch, {})[model] = result
        print(epoch, model, result["leaves"], result["cuts"], flush=True)
assert sum(map(len, actual.values())) == 7
assert actual.keys() == expected.keys()
with Path("replay.json").open("x") as output:
    json.dump(actual, output, indent=2, allow_nan=False)
    print(file=output)
PY
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 replay.json >artifacts.sha256
echo G451_BIRTH_COVERAGE_REPLAY_VERIFIED >COMPLETE
