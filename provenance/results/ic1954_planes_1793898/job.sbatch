#!/bin/bash
#SBATCH --job-name=rar-ic1954-planes
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=34G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_planes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_planes_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
mode=planes
options=(--extension --planes)
module purge
module load python/3.11
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_planes.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
out=$base/ic1954_planes_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf "%s\n" "$mode" > mode.txt
printf '%s\n' 'Static force solve. Zero snapshots and backups. Only intensity maps and photometry.' "free_bytes=$free" > output_policy.txt
data=$project/data/mhongoose
inputs=provenance/results/mhongoose_dr3_screen_inputs
register=provenance/results/ic1954_blind_inputs
parent=provenance/results/mhongoose_dr3_photometry_1765694
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$register" "$parent" | tar -xf -
(cd "$parent"; grep -Fxq MHONGOOSE_DR3_PHOTOMETRY_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$data/dr3_s4g"; sha256sum --strict --status -c "$out/$inputs/s4g.sha256")
(cd "$data/dr3_co"; sha256sum --strict --status -c "$out/$register/co.sha256")
sha256sum revision.txt mode.txt output_policy.txt job.sbatch "$inputs/"*.csv "$inputs/s4g.sha256" \
    "$register/co.sha256" "$parent/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/ic1954_blind.py \
    "$data" "$inputs" "$parent/light.json" "$data/dr3_co/ic1954_12m+7m+tp_co21_broad_mom0.fits" predictions "${options[@]}"
ref=provenance/results/ic1954_blind_1775038/predictions
git -C "$repo" archive "$rev" "$ref" | tar -xf -
cmp "$ref/report.json" predictions/report.json
/home/kjhan/miniconda3/bin/python -IsB - "$ref" <<'PY'
import csv, sys
from pathlib import Path
for name in ("radial_samples.csv","predictions.csv","matching.csv"):
    with open(Path(sys.argv[1])/name) as f:
        ref=[row for row in csv.DictReader(f) if float(row["co_factor"])==1.]
    with open(Path("predictions")/name) as f:
        new=list(csv.DictReader(f))
    assert new and new==ref, name
    print(name, len(new), "matched")
assert len(list(Path("predictions/maps").glob("*.npy")))==8
assert len(list(Path("predictions/maps").glob("*.npz")))==4
PY
sha256sum --strict --status -c inputs.sha256
sha256sum predictions/maps/* >planes.sha256
sha256sum inputs.sha256 job.sbatch revision.txt output_policy.txt mode.txt planes.sha256 predictions/*.{json,csv} > artifacts.sha256
echo IC1954_MIDPLANES_VERIFIED > COMPLETE
