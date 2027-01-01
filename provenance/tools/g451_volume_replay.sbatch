#!/bin/bash
#SBATCH --job-name=rar-g451-volume-replay
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --nice=10000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_volume_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_volume_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_volume_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 104857600
out=$base/analysis/g451_volume_replay_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read the two G451 z=48.98 checkpoints. No evolution, dumps or backups.' >policy.txt
for file in zoom_epoch.py peak_qpp_p3_epoch.py test_zoom_epoch_volume.py g451_well_history.inputs; do
    show "$file" >"$file"
    cmp "$file" <(git -C "$repo" show "6e324afb401ed4a88f10a6263cab8aca415416f5:provenance/tools/$file")
done
"$py" -sB -m unittest -v test_zoom_epoch_volume >tests.log 2>&1
sha256sum job.sbatch revision.txt policy.txt *.py tests.log g451_well_history.inputs >inputs.sha256
pids=()
for model in l q; do
    read -r name number checkpoint summary deck < <(awk -v m="$model" '$1=="step621" && $2==m {print $3,$4,$5,$6,$7}' g451_well_history.inputs)
    run=$base/runs/$name
    [[ $(realpath "$run") == "$run" && $number == 00004 && ! -e $run/FAILED ]]
    grep -Fxq "G451_STEP621_VERIFIED $model" "$run/COMPLETE"
    printf '%s  %s\n' "$checkpoint" "$run/checkpoint.sha256" "$summary" "$run/summary.json" \
        "$deck" "$run/effective.nml" >"$model.sha256"
    sha256sum --strict --status -c "$model.sha256"
    (
        (cd "$run"; sha256sum --strict --status -c checkpoint.sha256 artifacts.sha256)
        "$py" -sB - "$run" "$model" <<'PY'
import json
import math
from pathlib import Path
import sys
from zoom_epoch import measure

run, model = Path(sys.argv[1]), sys.argv[2]
expected = json.loads((run/"summary.json").read_text())
result = measure(run/"output_00004/data_00004.h5", model, 20, target=.020007157295233967, qumond_step=None)
if set(result) != set(expected):
    raise ValueError("The epoch summary keys changed")
for key, val in result.items():
    reference = expected[key]
    if isinstance(reference, float):
        if not math.isclose(val, reference, rel_tol=1.e-13, abs_tol=0):
            raise ValueError((key, val, reference))
    elif val != reference:
        raise ValueError((key, val, reference))
print(model, result["leaves"], "leaves, verified")
Path(model+".json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
PY
    ) &
    pids+=($!)
done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=$?; done
test "$status" = 0
sha256sum --strict --status -c inputs.sha256 l.sha256 q.sha256
sha256sum inputs.sha256 l.sha256 q.sha256 l.json q.json policy.txt tests.log revision.txt job.sbatch >artifacts.sha256
echo G451_VOLUME_PAIR_VERIFIED >COMPLETE
