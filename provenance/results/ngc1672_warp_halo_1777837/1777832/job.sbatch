#!/bin/bash
#SBATCH --job-name=rar-1672-warpfield
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=72G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_warp_field_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_warp_field_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
delta=$2
mesh=$3
case "$delta:$mesh" in 0:384|0.35:768|-0.35:768|0.75:768|1.0:768|0.6175:768) ;; *) exit 2 ;; esac
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1672_warp_field.sbatch")
out=$base/analysis/ngc1672_warp_field_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s %s\n' "$delta" "$mesh" > case.txt
inputs=provenance/results/mhongoose_dr3_screen_inputs
reference=provenance/results/mhongoose_ngc1672_outer_1766068
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$reference" | tar xf -
(cd "$reference";sha256sum --strict --status -c artifacts.sha256)
(cd "$project/data/mhongoose/dr3_s4g";sha256sum --strict --status -c "$out/$inputs/s4g.sha256")
(cd "$project/data/phangs_alma/ngc1672";sha256sum --strict --status -c "$out/$inputs/ngc1672_co.sha256")
sha256sum job.sbatch revision.txt case.txt provenance/tools/{ngc1672_outer_gas,ngc1672_warp_field,ngc1672_warp,ic1954_blind,ddo52_fixed_field,mhongoose_dr3_photometry}.py "$inputs/"{targets.csv,photometry.csv,files.csv,s4g.sha256,ngc1672_co.sha256} "$reference/light.json" > inputs.sha256
export RAR_WARP_AMPLITUDE_DEG=$delta OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/ngc1672_warp_field.py "$project/data" "$inputs" "$reference/light.json" phangs_geometry "$mesh" > solve.log
if [[ $delta == 0 ]];then
    git -C "$repo" show "$rev:provenance/results/ngc1672_outer_summary_1775523/1775503/forces.csv" > reference.csv
    /home/kjhan/miniconda3/bin/python -IsB - <<'PYTHON'
import csv,numpy as np
with open('reference.csv') as f:a=[r for r in csv.DictReader(f) if int(r['mesh'])==384 and r['case']=='measured']
with open('forces.csv') as f:b=list(csv.DictReader(f))
assert len(a)==len(b)==9
for x,y in zip(a,b):
    assert x.keys()==y.keys()
    for k in x:
        if k in ('geometry','case'): assert x[k]==y[k]
        else: np.testing.assert_allclose(float(x[k]),float(y[k]),rtol=1e-10,atol=0)
PYTHON
fi
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt case.txt inputs.sha256 solve.log forces.csv > artifacts.sha256
echo NGC1672_WARP_FIELD_VERIFIED > COMPLETE
