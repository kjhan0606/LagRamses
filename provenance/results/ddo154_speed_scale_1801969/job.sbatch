#!/bin/bash
#SBATCH --job-name=rar-ddo154-scale13
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_scale13_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_scale13_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_speed_scale.sbatch)
out=$base/ddo154_speed_scale_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" >revision.txt
cp "$0" job.sbatch
for name in ddo154_speed_scale bimond_ddo154_convergence ngc2403_external_halo ngc2403_cpu512_radial_holdout; do show "tools/$name.py" > "$name.py"; done
show results/ddo154_observed_1778230/iorio.txt >iorio.txt
show results/ddo154_photometric_halo_20261203/summary.json >halo.json
show results/ddo154_fixed_source_inputs_20261202/source_contract.json >source_contract.json
/home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import hashlib,json
from pathlib import Path
def digest(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
assert digest('iorio.txt') == json.loads(Path('source_contract.json').read_text())['inputs_sha256']['ddo154_onlinetab.txt']
assert digest('source_contract.json') == json.loads(Path('halo.json').read_text())['inputs_sha256']['source_contract']
PY
runs=("$base"/bimond_ddo154_disc_1768618_{0,1,2})
if [[ -n ${2:-} ]]; then
    [[ $2 =~ ^[0-9]+$ ]]
    runs+=("$base"/bimond_ddo154_disc_"$2"_{3,4})
fi
for dir in "${runs[@]}"; do
    (cd "$dir"; grep -Fxq BIMOND_DDO154_FIXED_DISC_CHECKED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$dir"/{inputs.sha256,summary.json,curves.csv} >>inputs.sha256
done
sha256sum *.py iorio.txt halo.json source_contract.json >>inputs.sha256
export MPLCONFIGDIR="$out/matplotlib"
/home/kjhan/miniconda3/bin/python -sB ddo154_speed_scale.py "${runs[@]}"
sha256sum --strict --status -c inputs.sha256
sha256sum scores.csv rings.csv inputs.sha256 revision.txt job.sbatch >artifacts.sha256
echo DDO154_SPEED_SHAPE_VERIFIED >COMPLETE
