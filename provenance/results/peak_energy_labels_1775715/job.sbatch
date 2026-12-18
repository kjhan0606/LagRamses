#!/bin/bash
#SBATCH --job-name=rar-energy-log
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_energy_labels_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_energy_labels_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_energy_labels.sbatch")
out=$base/analysis/peak_energy_labels_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:patch/cuRamses/update_time.f90" > new.f90
cp "$base/builds/paired_fft_1760792/source/patch/cuRamses/update_time.f90" old.f90
for f in $(git -C "$repo" ls-tree -r --name-only "$rev" tests |grep '^tests/dmo.*grammar_debug.sbatch$');do
    git -C "$repo" show "$rev:$f" > "${f##*/}"
done
sha256sum old.f90 new.f90 dmo*.sbatch > inputs.sha256
for name in old new;do
    {
        echo 'program test'
        echo 'real(8) :: mass_tot=0.157d0,epot_tot=-2.05d-9,ekin_tot=1.32d-9,eint_tot=2.59d-13'
        sed -n '/write(\*,779)/p; /^779 format/,+1p' "$name.f90"
        echo 'end program'
    } > "$name-test.f90"
    gfortran -Wall -Werror "$name-test.f90" -o "$name"
    "./$name" > "$name.txt"
done
/home/kjhan/miniconda3/bin/python -sB - <<'PY' > parsers.txt
from pathlib import Path
import re
old,new = (Path(k+".txt").read_text() for k in ("old","new"))
assert new == old.replace("Ekin_tot","Epot_tot").replace("Epop_tot","Ekin_tot")
assert "Epot_tot=-2.05E-09" in new and "Ekin_tot= 1.32E-09" in new
files = sorted(Path(".").glob("dmo*.sbatch"))
count=0
for f in files:
    patterns=re.findall(r'r"(Mtot=.*?Eint_tot=.*?)"',f.read_text())
    for pat in patterns:
        for line in (old,new):
            assert re.findall(pat,line)==[("1.57E-01","-2.05E-09","1.32E-09","2.59E-13")]
        assert not re.search(pat,new.replace("Epot_tot","Ekin_tot"))
        print(f)
        count+=1
assert count==5
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch *-test.f90 old.txt new.txt parsers.txt > artifacts.sha256
echo ENERGY_LABELS_VERIFIED > COMPLETE
