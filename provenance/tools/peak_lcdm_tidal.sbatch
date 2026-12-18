#!/bin/bash
#SBATCH --job-name=rar-lcdm-tidal
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_tidal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_tidal_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_lcdm_tidal_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_lcdm_tidal.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
l=$base/runs/peak_parent_lepoch_1774585
marker=LCDM100_EPOCH_VERIFIED
if [[ $# == 2 ]];then
    [[ $2 =~ ^[0-9]+$ ]]
    baseline=$l
    l=$base/runs/peak_parent_lepoch_$2
    marker=LCDM100_QUARTER_VERIFIED
    grep -Fxq ' aexp_step_limit=0.025' "$l/effective.nml"
    cmp "$baseline/effective.nml" <(sed '/^ aexp_step_limit=0.025$/d' "$l/effective.nml")
    # Job 1775998 wrote the generic marker despite its verified smaller step cap.
    if [[ "$l" == "$base/runs/peak_parent_lepoch_1775998" ]];then
        grep -Fxq c73f0f6bf95b25fc5e90f2892ce2e354e6bed66a "$l/revision.txt"
        grep -Fxq ' aexp_step_limit=0.025' "$l/effective.nml"
        cmp "$base/runs/peak_parent_lepoch_1774585/effective.nml" <(sed '/^ aexp_step_limit=0.025$/d' "$l/effective.nml")
        grep -Eq '"steps": 28,' "$l/summary.json"
        marker=LCDM100_EPOCH_VERIFIED
    fi
    prior=$base/analysis/peak_lcdm_tidal_1775984
    (cd "$prior";grep -Fxq LCDM_TIDAL_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cmp "$prior/l.json" "$baseline/summary.json"
    cp "$prior/summary.json" coarse.json
    cp "$prior/sites.tsv" coarse.tsv
fi
echo "$l" > source.txt
q=$base/runs/peak_parent_qepoch_minmod_1774530
ref=$base/analysis/peak_epoch_tidal_1775951
(cd "$l";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$ref";grep -Fxq EPOCH_TIDAL_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp "$ref/epoch.json" "$q/summary.json"
cmp "$l/selection.json" "$q/selection.json"
(cd "$q";grep 'output_00001/info_00001.txt$' artifacts.sha256|sha256sum --strict --status -c -)
grep -E 'Main step=|Fine step=|HDF5 output:|FFT direct solve DONE|Poisson checkpoint marker:' "$l/rank_0.log" > clock.txt
cp "$l/output_00001/POISSON_PHI_VALID" .
cp "$l/output_00001/info_00001.txt" l.info
cp "$q/output_00001/info_00001.txt" q.info
cp "$l/summary.json" l.json
cp "$ref/summary.json" q.json
cp "$ref/sites.tsv" q.tsv
cp "$ref/pilot.tsv" .
ln -s "$l/output_00001/data_00001.h5" data.h5
git -C "$repo" archive "$1" provenance/tools/{peak_lcdm_tidal,peak_l13_matter,lcdm_g434_trace_density,lcdm_g434_music_replay,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum provenance/tools/*.py *.info l.json q.json q.tsv pilot.tsv data.h5 clock.txt POISSON_PHI_VALID > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_lcdm_tidal.py > summary.json
sha256sum --strict --status -c inputs.sha256
if [[ $# == 2 ]];then
    cmp pilot.tsv "$prior/pilot.tsv"
    cmp q.json "$prior/q.json"
    cmp q.tsv "$prior/q.tsv"
    env -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB - <<'PYTHON' > sensitivity.json
import csv,json,math
def read(name):
    rows = list(csv.DictReader(open(name),delimiter="\t"))
    assert len(rows)==12
    return {(r["site"],r["radius"]):r for r in rows}
old,new = read("coarse.tsv"),read("sites.tsv")
assert len(old)==12 and old.keys()==new.keys()
assert json.load(open("l.json"))["steps"]>21
def compare(a,b):
    assert 0<a<math.inf and 0<b<math.inf and b!=1.
    return dict(coarse=a,fine=b,lcdm_fractional_change=a/b-1,
                abs_timestep_over_model=abs((a/b-1)/(1-b)),order_changed=(a-1)*(b-1)<0)
out=dict(box=compare(*(json.load(open(k))["qumond_over_lcdm"] for k in ("coarse.json","summary.json"))))
for key in old:
    for col in ("q_gas_m_s2","q_total_m_s2"):
        assert math.isclose(float(old[key][col]),float(new[key][col]),rel_tol=1e-10,abs_tol=0.)
    out["_".join(key)]=compare(float(old[key]["q_over_lcdm"]),float(new[key]["q_over_lcdm"]))
print(json.dumps(out,indent=2,allow_nan=False))
PYTHON
fi
sha256sum inputs.sha256 revision.txt job.sbatch source.txt *.info *.tsv *.json clock.txt POISSON_PHI_VALID > artifacts.sha256
echo LCDM_TIDAL_VERIFIED > COMPLETE
