#!/bin/bash
#SBATCH --job-name=rar-g434-ic-scalars
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_ic_scalars_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_ic_scalars_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/lcdm_g434_multifluid_l12_1594575
root=$base/analysis/lcdm_g434_ic_scalars_${SLURM_JOB_ID:?}
revision=${1:?Pass the committed full Git revision}
python=/home/kjhan/miniconda3/bin/python3

test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
test -f "$ic/COMPLETE"
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cp -p "$0" "$root/job.sbatch"
git -C "$repo" show "$revision:provenance/tools/g205_ic_scalar_audit.py" > "$root/audit.py"
printf '%s\n' "$revision" > "$root/source_revision.txt"
printf '%s\n' "$ic" > "$root/input_ic_path.txt"
awk '$2 ~ /^\.\/ics\/level_0(08|09|10|11|12)\/ic_(deltab|pvar_00001|refmap)$/ ||
    $2 == "./geometry_audit.json" {print}' "$ic/artifacts.sha256" > "$root/selected_inputs.sha256"
test "$(awk 'END {print NR}' "$root/selected_inputs.sha256")" -eq 16
(cd "$ic" && sha256sum -c "$root/selected_inputs.sha256" --status)

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH "$python" "$root/audit.py" "$ic" "$root/summary.json" --max-level 12
env -u LD_LIBRARY_PATH "$python" - "$root/summary.json" "$ic/geometry_audit.json" <<'PY'
import json
import math
from pathlib import Path
import sys

scalar, geometry = (json.loads(Path(path).read_text())["levels"] for path in sys.argv[1:])
if scalar.keys() != geometry.keys():
    raise ValueError("scalar and geometry audits cover different levels")
for level, measured in scalar.items():
    reference = geometry[level]
    expected = {
        "cells": math.prod(reference["shape_xyz"]),
        "delta_min": reference["fields"]["ic_deltab"]["min"],
        "delta_le_minus_one_count": reference["fields"]["ic_deltab"]["delta_le_minus_one_count"],
        "refmap_one_count": reference["fields"]["ic_refmap"]["one_count"],
    }
    for key, value in expected.items():
        if measured[key] != value:
            raise ValueError(f"level {level} {key}: {measured[key]} != {value}")
PY

(cd "$root" && sha256sum audit.py job.sbatch source_revision.txt input_ic_path.txt \
    selected_inputs.sha256 summary.json > artifacts.sha256 && sha256sum -c artifacts.sha256 --status)
printf 'scalar_audit=complete\nscope=raw_same_level_refmap_overlap\nRAMSES_evolution=none\n' > "$root/COMPLETE"
