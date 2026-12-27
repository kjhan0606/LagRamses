#!/bin/bash
#SBATCH --job-name=rar-g451-regions
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_region_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_region_history_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
[[ "$rev" =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_region_history.sbatch")
out=$base/analysis/g451_region_history_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_region_history zoom_inner_spin zoom_paired_ages ramses_snapshot_units \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
auxiliary() {
    local dir=$base/analysis/$1 marker=$2
    shift 2
    test -f "$dir/COMPLETE"
    if [[ -n "$marker" ]]; then grep -Fxq "$marker" "$dir/COMPLETE"; fi
    sha256sum "$dir"/{COMPLETE,artifacts.sha256} >>inputs.sha256
    (cd "$dir"; sha256sum --strict --status -c artifacts.sha256)
    while (($#)); do
        awk -v name="$1" '$2==name{n++} END{if(n!=1)exit 1}' "$dir/artifacts.sha256"
        sha256sum "$dir/$1" >>inputs.sha256
        cp "$dir/$1" "$2"
        cmp "$dir/$1" "$2"
        shift 2
    done
}
auxiliary g451_gas_origins_1803876 'g451 GAS_ORIGINS_VERIFIED' origins.csv.gz origins.csv.gz
auxiliary zoom_inner_origins_1804608 '' membership.csv membership.csv history.csv history.csv
auxiliary zoom_trace_growth_g451_1802155 'g451 TRACE_GROWTH_VERIFIED' \
    cells.csv epoch_cells.csv growth.json epoch_growth.json
auxiliary zoom_trace_growth_g451_resume_1802862 'g451_resume TRACE_GROWTH_VERIFIED' \
    cells.csv resume_cells.csv growth.json resume_growth.json
checkpoint_pair() {
    local stage=$1 marker=$2 idx=$3 q=$4 l=$5 model dir
    local -a paths=()
    for model in l q; do
        dir=$base/runs/g451_${stage}_${model}_${!model}
        sha256sum "$dir"/{COMPLETE,artifacts.sha256,checkpoint.sha256,summary.json} \
            "$dir/output_$idx/info_$idx.txt" >>inputs.sha256
        (cd "$dir"
         grep -Fxq "G451_${marker}_VERIFIED $model" COMPLETE
         grep -Fxq "$idx" "output_$idx/COMPLETE"
         awk -v file="output_$idx/data_$idx.h5" '$2==file{n++} END{if(n!=1)exit 1}' checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        paths+=("$dir/output_$idx/data_$idx.h5")
    done
    echo "$stage ${paths[*]}" >>snapshots.txt
}
checkpoint_pair epoch EPOCH 00001 1801899 1801900
checkpoint_pair resume RESUMED 00002 1802555 1802556
checkpoint_pair extend EXTENDED 00003 1804769 1804770
py=/home/kjhan/miniconda3/bin/python
"$py" -sB g451_region_history.py
"$py" -sB - <<'PY'
import json
import numpy as np
from pathlib import Path
history = json.loads(Path("region_history.json").read_text())
assert list(history) == ["epoch", "resume", "extend"]
t = np.genfromtxt("parent_cells.csv", names=True, delimiter=",")
assert len(t) == 2015 and np.all(t["intersection"] <= t["union"])
for m in ("l", "q"):
    last = t[f"{m}_initial"]
    for stage in history:
        values = t[f"{m}_{stage}"]
        regions = history[stage]["models"][m]["regions"]
        for key, n in (("full", 2015), ("intersection", 175), ("union", 223)):
            cut = np.ones(len(t), dtype=bool) if key == "full" else t[key] == 1
            assert cut.sum() == n and regions[key]["cells"] == n
            assert np.sum(values[cut] > last[cut]) == regions[key]["gaining_since_last"]
            np.testing.assert_allclose(values[cut].mean(), regions[key]["density_over_mean"], rtol=1.e-13)
        if stage != "extend":
            ref = json.loads(Path(stage+"_growth.json").read_text())["models"][m]
            np.testing.assert_allclose(regions["full"]["density_over_mean"],
                                       ref["final_density_over_mean"], rtol=1.e-12)
            if stage == "resume":
                assert regions["full"]["gaining_since_last"] == ref["parent_cells_gaining_gas"]
        last = values
PY
gzip -n parent_cells.csv
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 snapshots.txt *.py *.json *.csv *.csv.gz >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_REGION_HISTORY_VERIFIED >COMPLETE
