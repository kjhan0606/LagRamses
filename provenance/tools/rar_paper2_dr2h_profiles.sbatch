#!/bin/bash
#SBATCH --job-name=rar-dr2h-grz
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_profiles_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_profiles_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_profiles.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
parent=$base/rar_p2_dr2h_optical_1769304
(cd "$parent"; grep -Fxq WALLABY_DR2H_PAPER2_OPTICAL_REVIEW_COMPLETE COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
test "$(df -B1 --output=avail "$base" |tail -1)" -gt "$((6*1024**3))"
out=$base/rar_p2_dr2h_profiles_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
d=provenance/results/rar_p2_dr2h_optical_1769304
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_wallaby_{native_optical,optical_geometry}.py "$d"/{footprint,merged_audit,xsc_matches}.csv | tar xf -
for file in "$d"/*.csv; do cmp "$file" "$parent/${file##*/}"; done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" - "$d/footprint.csv" <<'PY'
import csv,sys
with open(sys.argv[1]) as f:
    rows=list(csv.DictReader(f))
assert len(rows)==len({r['name'] for r in rows})==55
with open('requests.csv','x') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['name','review_priority'])
    for r in rows:
        if r['primary_priority']=='1' and r['dr10_centre']=='1':
            w.writerow([r['name'],'native'])
PY
sha256sum provenance/tools/*.py "$d"/*.csv job.sbatch revision.txt requests.csv > inputs.sha256
"${py[@]}" provenance/tools/rar_paper2_wallaby_native_optical.py "$d/merged_audit.csv" requests.csv products --expected 26 --native-limit-mib 320 > retrieval.txt
sha256sum inputs.sha256 native_manifest.csv ancillary_manifest.csv retrieval.txt > retrieval.sha256
"${py[@]}" provenance/tools/rar_paper2_wallaby_optical_geometry.py "$d/merged_audit.csv" "$d/xsc_matches.csv" native_manifest.csv ancillary_manifest.csv products/native products/ancillary --expected 26 > summary.txt
sha256sum --strict --status -c inputs.sha256 retrieval.sha256
sha256sum inputs.sha256 retrieval.sha256 requests.csv native_manifest.csv ancillary_manifest.csv retrieval.txt geometry_summary.csv geometry_fits.csv stellar_profiles.csv summary.txt > artifacts.sha256
echo WALLABY_DR2H_OPTICAL_PROFILES_COMPLETE > COMPLETE
