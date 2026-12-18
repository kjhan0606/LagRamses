#!/bin/bash
#SBATCH --job-name=rar-1672-gas
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=14G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_outer_gas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_outer_gas_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
script=provenance/tools/ngc1672_outer_gas.sbatch
inputs=provenance/results/mhongoose_dr3_screen_inputs
reference=provenance/results/mhongoose_ngc1672_outer_1766068
cmp "$0" <(git -C "$repo" show "$rev:$script")
out=$base/analysis/ngc1672_outer_gas_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$reference" | tar xf -
(cd "$reference";sha256sum --strict --status -c artifacts.sha256)
(cd "$project/data/mhongoose/dr3_s4g";sha256sum --strict --status -c "$out/$inputs/s4g.sha256")
(cd "$project/data/phangs_alma/ngc1672";sha256sum --strict --status -c "$out/$inputs/ngc1672_co.sha256")
sha256sum job.sbatch revision.txt "$inputs/"{targets.csv,photometry.csv,files.csv,s4g.sha256,ngc1672_co.sha256} "$reference/light.json" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/ngc1672_outer_gas.py "$project/data" "$inputs" "$reference/light.json" "${@:2}"
sha256sum --strict --status -c inputs.sha256
if [[ ${3:-} == frames ]];then
    sha256sum job.sbatch revision.txt inputs.sha256 frames.csv forces_{384_192,512_192,512_256,768_192,768_288}.csv > artifacts.sha256
    echo NGC1672_FRAMES_VERIFIED > COMPLETE
    exit 0
fi
if [[ ${3:-} == resolution ]];then
    case $2 in
        phangs_geometry) old=1775503 ;;
        hi_geometry) old=1775501 ;;
        infrared_geometry) old=1775522 ;;
        *) exit 2 ;;
    esac
    git -C "$repo" show "$rev:provenance/results/ngc1672_outer_summary_1775523/$old/forces.csv" > old.csv
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - <<'PYTHON'
import csv,numpy as np
def read(f):
    with open(f) as stream:
        return [r for r in csv.DictReader(stream) if int(r['mesh'])==384]
a,b=map(read,['old.csv','forces_384_192.csv'])
assert len(a)==len(b)==45
for x,y in zip(a,b):
    assert x.keys()==y.keys()
    for k in x:
        if k in ('geometry','case'):assert x[k]==y[k]
        else:np.testing.assert_allclose(float(x[k]),float(y[k]),rtol=1e-10,atol=0)
PYTHON
    sha256sum job.sbatch revision.txt inputs.sha256 old.csv forces_{384_192,512_192,512_256,768_192,768_288}.csv > artifacts.sha256
else
    sha256sum job.sbatch revision.txt inputs.sha256 forces.csv > artifacts.sha256
fi
echo NGC1672_OUTER_GAS_VERIFIED > COMPLETE
