#!/bin/bash
#SBATCH --job-name=rar-g434-n49
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=1-18:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_newton_z49_staged_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_newton_z49_staged_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?committed revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_newton_z49_staged.sbatch")
qumond=$base/runs/qumond_g434_sources_1765640
newton=$base/runs/qumond_g434_sources_1774968
(
    cd "$qumond"
    grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
)
(
    cd "$newton"
    grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
)
target=$(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$qumond/summary.json" "$newton/summary.json" <<'PY'
import json
import math
import sys
with open(sys.argv[1]) as stream:
    q = json.load(stream)
with open(sys.argv[2]) as stream:
    n = json.load(stream)
target = float(q["final_scale_factor"])
assert math.isfinite(target) and 0.020 <= target <= 0.0202
assert 0 < float(n["final_scale_factor"]) < target
print(f"{target:.17f}")
PY
)
printf 'Newtonian baryon-only control, same original fields and background as QUMOND.\n'
printf 'Target aexp=%s is the QUMOND checkpoint; output is at the first completed step at or after it.\n' "$target"
printf 'One checkpoint, estimated 15.43 GB, maximum 24 GiB; no backups.\n'
runner=$(mktemp "${TMPDIR:-/tmp}/g434-newton-runner.XXXXXXXX")
trap 'rm -f "$runner"' EXIT
git -C "$repo" show "$rev:provenance/tools/qumond_g434_sources.sbatch" > "$runner"
bash "$runner" "$rev" 1763309 adaptive 1774968 adaptive_target 1764118 1763967 1763964 1764124 200 "$target" --newton
