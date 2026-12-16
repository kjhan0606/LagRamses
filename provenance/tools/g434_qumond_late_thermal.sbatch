#!/bin/bash
#SBATCH --job-name=rar-g434-late-thermal
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_late_thermal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_late_thermal_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full analysis revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_qumond_late_thermal.sbatch")
early=$base/runs/qumond_g434_sources_1764313
late=$base/runs/qumond_g434_sources_1764616
lcdm_mask=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008/ic_refmap
qumond_mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
for run in "$early" "$late"; do
    (cd "$run"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE)
done
out=$base/analysis/g434_qumond_late_thermal_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
early_snapshot=$early/output_00002/data_00002.h5
late_snapshot=$late/output_00003/data_00003.h5
test -f "$late_snapshot" && test ! -L "$late_snapshot"
awk -v checkpoint="$early/checkpoint.sha256" '$2 == checkpoint {print}' "$late/parents.sha256" |
    sha256sum --strict --status -c -
late_sha=$(awk '$2=="output_00003/data_00003.h5" {print $1}' "$late/checkpoint.sha256")
[[ "$late_sha" =~ ^[a-f0-9]{64}$ ]]
printf '%s  %s\n' \
    7c6889848c3dce8ed3e2208479015e17644ccf2b23e99d09bdb05a88bafa84d8 "$lcdm_mask" \
    f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$qumond_mask" \
    b4e3ee7f6d145bdedc6227e1e43e4d2e531a92badb9a2eeb8a323f35bd323e70 "$early_snapshot" \
    "$late_sha" "$late_snapshot" > inputs.sha256
sha256sum job.sbatch revision.txt provenance/tools/*.py "$early/checkpoint.sha256" \
    "$late/parents.sha256" "$late/checkpoint.sha256" "$early/COMPLETE" "$late/COMPLETE" >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE
        /home/kjhan/miniconda3/bin/python -sB)
"${python[@]}" - "$early_snapshot" "$late_snapshot" <<'PYTHON' > epochs.tsv
import sys

import h5py

print("coarse_step\taexp\tredshift")
for path, expected in zip(sys.argv[1:], (8, 24), strict=True):
    with h5py.File(path, 'r') as snapshot:
        header = snapshot["header"].attrs
        step = int(header["nstep_coarse"].item())
        if step != expected:
            raise ValueError(f"{path}: expected coarse step {expected}, found {step}")
        aexp = float(header["aexp"].item())
        print(f"{step}\t{aexp:.15g}\t{1/aexp-1:.12g}")
PYTHON
"${python[@]}" provenance/tools/g434_matched_thermal.py \
    "$lcdm_mask" "$qumond_mask" "$early_snapshot" "$late_snapshot" thermal_history.json --qumond-history
sha256sum --strict --status -c inputs.sha256
sha256sum thermal_history.json epochs.tsv inputs.sha256 > artifacts.sha256
printf '%s\n' G434_QUMOND_LATE_THERMAL_VERIFIED > COMPLETE
