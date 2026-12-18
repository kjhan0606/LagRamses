#!/bin/bash
#SBATCH --job-name=rar-dr2h-hi
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_hi_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_hi_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_hi.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
opt=$base/rar_p2_dr2h_profiles_1773173
chan=$base/rar_p2_dr2h_chancount_${2:?channel job}
(cd "$opt"; grep -Fxq WALLABY_DR2H_OPTICAL_PROFILES_COMPLETE COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$chan"; grep -Fxq WALLABY_DR2H_PAPER2_CHANNEL_COUNT_FINISHED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/rar_p2_dr2h_hi_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
d=provenance/results/rar_p2_dr2h_optical_1769304
frame=provenance/results/wallaby_dr2h_paper2_frame
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_wallaby_{hi_radial,optical_geometry}.py "$d"/{merged_manifest,merged_audit}.csv "$frame" | tar xf -
(cd "$frame"; sha256sum --strict --status -c inputs.sha256)
cmp "$chan/$d/merged_manifest.csv" "$d/merged_manifest.csv"
cmp "$opt/$d/merged_audit.csv" "$d/merged_audit.csv"
sha256sum provenance/tools/*.py "$d"/*.csv "$frame/source_metadata.csv" "$opt"/{geometry_summary,geometry_fits,requests}.csv "$chan/manifest.csv" job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=1
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" - "$d" "$opt" "$chan" "$frame" <<'PY'
import csv,sys
from pathlib import Path
d,opt,chan,frame=map(Path,sys.argv[1:])
def table(p):
    with p.open() as f:
        rows=list(csv.DictReader(f))
    result={r['name']:r for r in rows}
    assert len(result)==len(rows)
    return result
mom=table(d/'merged_manifest.csv')
counts=table(chan/'manifest.csv')
geom=table(opt/'geometry_summary.csv')
assert geom.keys()==table(opt/'requests.csv').keys() and len(geom)==26
assert len(mom)==55 and mom.keys()==counts.keys()
assert geom.keys()<=mom.keys()
with (frame/'source_metadata.csv').open() as f:
    metadata=list(csv.DictReader(f))
Path('maps').mkdir()
for name,row in mom.items():
    assert counts[name]['plane']==row['plane']
    identity=[r for r in metadata if r['name']==name and r['team_release']==row['team_release']]
    assert len(identity)==1 and identity[0]['id']==row['id']
    if name in geom:
        assert float(identity[0]['qflag'])==0
    file=row['file']
    assert Path(file).name==file and file.endswith('_mom0.fits')
    (Path('maps')/file).symlink_to(Path(row['map_dir'])/file)
PY
# Use the DR1 noise convention conditionally. No spectral data enter the test.
"${py[@]}" provenance/tools/rar_paper2_wallaby_hi_radial.py "$d/merged_audit.csv" "$opt/geometry_summary.csv" "$opt/geometry_fits.csv" "$frame/source_metadata.csv" "$frame/source_metadata.csv" "$d/merged_manifest.csv" "$chan/manifest.csv" maps "$chan/channel_count" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 hi_summary.csv hi_fits.csv hi_profiles.csv summary.txt > artifacts.sha256
echo WALLABY_DR2H_HI_PROFILES_COMPLETE > COMPLETE
