#!/bin/bash
#SBATCH --job-name=rar-l13-sync
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_sync_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_sync_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cut13_sync.sbatch")
case $2 in
    early) sync=1778566; step=8 ;;
    segment) sync=1778577; step=160 ;;
    *) exit 2 ;;
esac
src=$base/analysis/peak_zoom_sync_$sync
out=$base/analysis/peak_cut13_sync_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$src";grep -Fxq "LCDM_TARGET_VERIFIED $step" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$src/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_sync.sbatch")
cp "$src/candidate.nml" l14.nml
cp "$src"/{epoch.txt,summary.json} .
git -C "$repo" show "$rev:provenance/results/peak_zoom_lepoch_1776871/effective.nml" > early14.nml
git -C "$repo" show "$rev:provenance/results/peak_cut13_lcdm_1778200/effective.nml" > early13.nml
sha256sum job.sbatch revision.txt early*.nml l14.nml epoch.txt summary.json "$src"/{inputs.sha256,artifacts.sha256} > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$step" <<'PY'
import json,sys,math,h5py
from pathlib import Path
step=int(sys.argv[1])
s=json.loads(Path('summary.json').read_text())
target=Path('epoch.txt').read_text().strip()
assert s['step']==step and float(target)==s['target']
with h5py.File(s['snapshot']) as f:
    hdr=f['header'].attrs
    assert hdr['nstep_coarse'].item()==step
    assert hdr['aexp'].item()==s['header'] and math.isclose(s['header'],s['target'],rel_tol=1e-14)
def change(text,a,b):
    assert text.count(a+'\n')==1
    return text.replace(a+'\n',b+'\n')
a=Path('early13.nml').read_text()
b=Path('early14.nml').read_text()
check=a
for old,new in [('! Peak control, z=99 L8-13 ICs, L14 allowed.','! Compact pilot, z=99 L8-14 ICs, L15 allowed.'),
                ("  initfile(6)='ic13'","  initfile(6)='ic13'\n  initfile(7)='ic14'"),
                ('  levelmax=14','  levelmax=15'),('  rar_birth_level=13','  rar_birth_level=14'),
                ('  mass_cut_refine=3.06858662690203076d-12','  mass_cut_refine=3.83573328362753845d-13')]:
    check=change(check,old,new)
assert check==b
def update(t):
    if step==160:
        t=change(t,'  nstepmax=16','  nstepmax=160')
        t=change(t,'  aexp_step_limit=0.0009','  aexp_step_limit=0.0025')
    return change(t,'  aout=0.01007596192292711','  aout='+target)
assert update(b)==Path('l14.nml').read_text()
if step==8:
    assert update(a)==a
Path('candidate.nml').write_text(update(a))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json epoch.txt l14.nml candidate.nml > artifacts.sha256
echo "CUT13_TARGET_VERIFIED $step" > COMPLETE
