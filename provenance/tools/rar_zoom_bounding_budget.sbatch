#!/bin/bash
#SBATCH --job-name=rar-zoom-bounds
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_bounds_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_bounds_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_zoom_bounding_budget.sbatch")
out=$base/analysis/zoom_bounding_budget_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
git -C "$repo" show "$rev:provenance/results/lcdm_photometric_zoom_1578501/summary.json" > g434.json
git -C "$repo" show "$rev:provenance/results/ngc7793_parent_trace_1768651/summary.json" > candidates.json
cp "$0" job.sbatch
printf '%s\n' "$rev" > code_revision.txt
sha256sum g434.json candidates.json job.sbatch code_revision.txt > inputs.sha256
/home/kjhan/miniconda3/bin/python3 - <<'PY'
import csv, json, math

data = [(json.load(open('g434.json')), {434}), (json.load(open('candidates.json')), {487,498,503})]
rows=[]
for doc, wanted in data:
    assert doc['parent_IC_grid'] == [256,256,256]
    for obj in doc['candidates']:
        if obj['group_id'] not in wanted:
            continue
        trace=next(t for t in obj['traces'] if t['radius_multiple_R200c']==3.0)
        widths=trace['periodic_minimum_bbox_width_xyz']
        dims=[round(w*4096) for w in widths]
        assert all(abs(a*4096-b)<1e-9 for a,b in zip(widths,dims))
        cells=math.prod(dims)
        rows.append({'group_id':obj['group_id'],'traced_cells':trace['union_particle_count'],
                     'minimum_box_level12_nx':dims[0],'minimum_box_level12_ny':dims[1],
                     'minimum_box_level12_nz':dims[2],'minimum_box_cells':cells,
                     'minimum_12_float32_fields_gib':cells*12*4/1024**3})
assert {r['group_id'] for r in rows} == {434,487,498,503}
with open('bounds.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n'); w.writeheader(); w.writerows(sorted(rows,key=lambda x:x['group_id']))
json.dump({'definition':'Unpadded periodic axis-aligned bounding box of entire 3R200c parent cells represented on a level-12 grid, assuming one rectangular array for each of 12 float32 fields.', 'scope':'Geometric lower bound for full-cell coverage, not MUSIC prediction or safe resource request. Excludes ellipsoid expansion, padding, coarse levels, FFT work arrays, noise caches, metadata and RAMSES snapshots. A center-only mask need not cover full cells.', 'reference_group434_measured_ic_and_work_bytes':26501272945,'rows':rows},open('summary.json','w'),indent=2)
PY
sha256sum -c inputs.sha256 --status
sha256sum bounds.csv summary.json > results.sha256
touch COMPLETE
