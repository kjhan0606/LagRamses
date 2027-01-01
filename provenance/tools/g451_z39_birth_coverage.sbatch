#!/bin/bash
#SBATCH --job-name=rar-g451-z39-birth-coverage
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_birth_coverage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_birth_coverage_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 3 && $1 =~ ^[a-f0-9]{40}$ && $2 =~ ^[lq]$ && $3 =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1 model=$2 writer=$3
run=$base/runs/g451_z39_${model}_$writer
out=$base/analysis/g451_z39_birth_coverage_${model}_${SLURM_JOB_ID:?}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_z39_birth_coverage.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

(
    cd "$run"
    test ! -e FAILED
    grep -Fxq "G451_Z39_VERIFIED $model" COMPLETE
    awk '$2 == "output_00005/data_00005.h5" { found++ } END { exit found != 1 }' checkpoint.sha256
)
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
for name in g451_region_history g451_sf_coverage g451_birth_conditions g451_rank_epoch \
            g451_writer ramses_snapshot_units zoom_inner_spin zoom_paired_ages \
            lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done
origin=g451_region_history_1860287
for name in origins.csv.gz history.csv membership.csv; do
    cp "$base/analysis/$origin/$name" .
    show "results/$origin/artifacts.sha256" | awk -v name="$name" '$2 == name' |
        sha256sum --strict --status -c -
done
if [[ $model == q && $writer == 1910324 ]]; then
    show results/g451_z39_birth_coverage_1918661/birth_coverage.json >reference.json
fi
sha256sum "$run/"{COMPLETE,artifacts.sha256,checkpoint.sha256,effective.nml,summary.json} >parents.sha256
printf '%s\n' 'Read the verified native HDF5 checkpoint. Zero new snapshots and backups.' >output-policy.txt
sha256sum job.sbatch revision.txt output-policy.txt parents.sha256 *.py origins.csv.gz history.csv membership.csv >inputs.sha256
if [[ -f reference.json ]]; then sha256sum reference.json >>inputs.sha256; fi

# Verify the sealed input in parallel with the native cell scan.
(
    cd "$run"
    sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
    printf '%s\n' 'Verified the source artifacts and native checkpoint.'
) >verification.txt 2>&1 &
check_pid=$!
scan_status=0
/home/kjhan/miniconda3/bin/python -sB - "$run" "$model" "$writer" <<'PY' || scan_status=$?
import json
from pathlib import Path
import sys

import numpy as np

from g451_rank_epoch import verify_l32_z39, verify_recovered_q39
from g451_region_history import measure, registration

run = Path(sys.argv[1])
model, writer = sys.argv[2:]
verify = {"l": verify_l32_z39, "q": verify_recovered_q39}[model]
checkpoint = verify(run)
ids, cells, masks, _ = registration()
lookup = np.full((256,) * 3, -1, dtype=np.int32)
lookup[tuple(cells.T)] = np.arange(ids.size)
_, _, gas = measure(checkpoint, model, ids, masks, lookup, coverage_ic_level=12)
coverage = gas["birth_coverage"]
writer_summary = json.loads((run / "summary.json").read_text())
densest_zone = max((zone for zone, result in coverage["zones"].items() if result["peak"]),
                   key=lambda zone: coverage["zones"][zone]["peak"]["nh_cm3"])
result = dict(writer_job=writer, stars=gas["active_stars"], births=gas["births"],
              gas_refinement=gas["gas_refinement"],
              sinks=writer_summary["sinks"], densest_zone=densest_zone, **coverage)
if model == "q" and writer == "1910324":
    original = json.loads(Path("reference.json").read_text())
    assert {k: v for k, v in result.items() if k != "gas_refinement"} == original
    assert result["gas_refinement"]["parents"][12]["tagged_leaves"] == gas["tagged_leaves_by_level"][12]
    print("Reproduced the full birth census from job 1918661.")
with Path("birth_coverage.staged.json").open("x") as stream:
    json.dump(result, stream, indent=2, allow_nan=False)
    print(file=stream)
print(model, result["redshift"], densest_zone, coverage["zones"][densest_zone]["peak"], result["cuts"])
PY
check_status=0
wait "$check_pid" || check_status=$?
((scan_status == 0 && check_status == 0))
sha256sum --strict --status -c inputs.sha256 parents.sha256
mv birth_coverage.staged.json birth_coverage.json
sha256sum job.sbatch revision.txt parents.sha256 output-policy.txt inputs.sha256 \
    verification.txt birth_coverage.json >artifacts.sha256
printf 'G451_Z39_BIRTH_COVERAGE_VERIFIED %s\n' "$model" >COMPLETE
