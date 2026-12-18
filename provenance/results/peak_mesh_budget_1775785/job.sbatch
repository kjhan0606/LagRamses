#!/bin/bash
#SBATCH --job-name=rar-mesh-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_mesh_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_mesh_budget_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
level=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_mesh_budget.sbatch")
out=$base/analysis/peak_mesh_budget_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in lcdm_g434_metal_layout lcdm_g434_metal_pair lcdm_peak_l13_gate lcdm_peak_base_tree lcdm_g434_trace_density g434_sink_tree_summary qumond_g434_sources;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$f.py" > "$f.py"
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
case "$level" in
    13) seed=peak_pilot_l13_1775518;;
    14) seed=peak_pilot_l14_1775743;;
    *) exit 2;;
esac
ln -s "$base/initial_conditions/$seed" zoom
(cd zoom;grep -Fxq "PAIRED_L${level}_MEASURED" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
for ((i=8;i<=level;i++));do
    ln -s "zoom/l/ics/level_0$(printf '%02d' "$i")" "raw$i"
    mkdir "ic$i"
    ln -s "../raw$i/ic_refmap" "ic$i/ic_refmap"
    ln -s "../raw$i/ic_pvar_00001" "ic$i/ic_pvar_00013"
done
(cd zoom;grep -E '  l/ics/level_[0-9]+/ic_(refmap|pvar_00001)$' products.sha256 |sha256sum --strict --status -c -)
sha256sum *.py zoom/{summary.json,products.sha256} ic*/* > inputs.sha256
if [[ $level == 13 ]];then
    d=$base/runs/peak_pilot_l13_1775518_l
    q=$base/runs/qumond_peak_l13_gate_1772596
    for src in "$d" "$q";do (cd "$src";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256);done
    ln -s "$d"/{matched.json,run.log,tree_summary.json,base} .
    sha256sum matched.json run.log tree_summary.json base/* "$q"/{registration.json,rank_0.log} >> inputs.sha256
    "$py" -B lcdm_peak_l13_gate.py audit
    "$py" -B lcdm_peak_base_tree.py merged > base_summary.json
    "$py" -B qumond_g434_sources.py audit "$q/rank_0.log" --expected-steps 1 --timestep-cap 0.01 --adaptive --registration "$q/registration.json" > q_summary.json
    cmp summary.json "$d/summary.json"
    cmp base_summary.json "$d/base_summary.json"
    cmp q_summary.json "$q/summary.json"
    test "$(wc -l < q_summary.json)" -gt 10
    echo REPLAY_MATCHED > replay.txt
else
    echo PROJECTION_ONLY > replay.txt
fi
"$py" -B - "$level" <<'PY' > budget.json
import json,sys
from pathlib import Path
from lcdm_peak_l13_gate import buffered_grids
last=int(sys.argv[1])
reg=json.loads(Path('zoom/summary.json').read_text())
assert reg["site"]=="l_PP" and set(map(int,reg["levels"]))==set(range(8,last+1))
mask={k:dict(marked_cells=v["marked"]) for k,v in reg["levels"].items()}
if last==14:
    assert reg["levels"]["14"]["inner_cells"]==33*64**3
    Path("matched.json").write_text(json.dumps(dict(mask,box_mpc_h=100.,finest_ic=14)))
grids=buffered_grids()
counts={i:8*g-grids.get(i+1,0) for i,g in grids.items()}
octs=(8**8-1)//7+sum(g for i,g in grids.items() if i>8)
assert sum(counts.values())==1+7*octs
assert min(counts.values())>0 and sum(n*8**(last-i) for i,n in counts.items())==8**last
assert counts[last]>=mask[str(last)]["marked_cells"]
if last==13:
    assert {str(k):v for k,v in counts.items()}==json.loads(Path("summary.json").read_text())["particles_by_initial_level"]
raw=(8**8-1)//7+sum(mask[str(i)]["marked_cells"] for i in range(8,last))
chem=sum(Path(f"ic{i}/ic_refmap").stat().st_size for i in range(8,last+1))
assert 4*chem < 6*2**30 and max(octs,raw)<20000000 and sum(counts.values())<128000000
print(json.dumps(dict(last=last,raw_octs=raw,buffered_octs=octs,cdm=sum(counts.values()),
    counts=counts,buffered_grids=grids,generated_bytes=dict(l=3*chem,q=4*chem)),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch budget.json replay.txt > artifacts.sha256
echo "MESH_BUDGET_VERIFIED $level" > COMPLETE
