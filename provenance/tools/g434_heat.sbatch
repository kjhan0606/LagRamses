#!/bin/bash
#SBATCH --job-name=rar-g434-heat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_heat_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
case "$mode" in baseline|half|all|spacing) ;; *) exit 2;;esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_heat.sbatch)
d=$base/analysis/g434_heat_$SLURM_JOB_ID
mkdir "$d";cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
echo "Read-only Group 434 energy analysis. No snapshots or backups." >policy.txt
show tools/g434_heat.py > audit.py
prior=$base/runs/g434_slope_pair_W8MjlTtE
check(){
    local root=$1 id=$2 marker=$3 pin=$4
    (cd "$root";grep -Fxq "$id" jobid.txt;grep -Fxq "$marker" COMPLETE;grep -Fxq "$pin" revision.txt
     sha256sum --strict --status -c staged.sha256 inputs.sha256 artifacts.sha256)
    sha256sum "$root"/{artifacts.sha256,inputs.sha256,staged.sha256} >> inputs.sha256
}
check "$prior" 1791896 G434_SLOPE_DIAGNOSTIC_ONLY 9c3863be373cea69e04f0d81c81a81e514689dbd
cp "$prior/result.json" baseline.json
cp "$prior/audit.py" g434_slope_pair.py
cp "$prior/g434_verified_epoch.py" .
cmp baseline.json <(show results/g434_slope_pair_1791896/result.json)
args=("moncen_04=$prior/moncen" "minmod_04=$prior/minmod")
half(){
    local root=$1 name=$2
    cmp "$prior/ramses_final3d" "$root/ramses_final3d"
    cmp "$prior/fields.sha256" "$root/fields.sha256"
    cmp "$root/trial/effective.nml" <(sed -e 's/^  nstepmax=8$/  nstepmax=18/' -e 's/^  nremap=10$/  nremap=20/' \
        -e 's/^  courant_factor=0.4$/  courant_factor=0.2/' "$prior/$name/effective.nml")
    args+=("${name}_02=$root/trial")
}
if [[ $mode != baseline ]];then
    mm=$base/runs/g434_courant_bKdvT9yn
    check "$mm" 1792251 G434_COURANT_DIAGNOSTIC_ONLY e92fd878c1203a48a10c65789e4096aeaa289e0f
    half "$mm" minmod
fi
if [[ $mode == spacing ]]; then
    fine=/gpfs/kjhan/RAR_QUMOND/runs/g434_courant_giOlc6Lh
    check "$fine" 1792736 G434_COURANT_DIAGNOSTIC_ONLY 49197ea7e510548762dbb67f36363f647395a2f1
    cmp "$prior/ramses_final3d" "$fine/ramses_final3d"
    cmp "$prior/fields.sha256" "$fine/fields.sha256"
    cmp "$fine/trial/effective.nml" <(sed -e 's/^  nstepmax=8$/  nstepmax=38/' -e 's/^  nremap=10$/  nremap=40/' \
        -e 's/^  courant_factor=0.4$/  courant_factor=0.1/' "$prior/minmod/effective.nml")
    args+=("minmod_01=$fine/trial")
fi
if [[ $mode == all ]]; then
    mc=/gpfs/kjhan/RAR_QUMOND/runs/g434_courant_HaC4DhqJ
    check "$mc" 1792657 G434_COURANT_DIAGNOSTIC_ONLY 321bcb1a679eb98cde4133fcfba10b878a176c74
    half "$mc" moncen
fi
sha256sum job.sbatch revision.txt mode.txt *.py baseline.json >>inputs.sha256
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB audit.py "${args[@]}" > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt mode.txt policy.txt inputs.sha256 budget.json series.json report.txt > artifacts.sha256
echo G434_HEAT_BUDGET_MEASURED > COMPLETE
