#!/bin/bash
#SBATCH --job-name=rar-dwarf-screen
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_zoom_screen_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_zoom_screen_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
root=$base/dwarf_zoom_screen_${SLURM_JOB_ID:?}
mkdir "$root"; cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/dwarf_zoom_screen.sbatch")
cp "$0" job.sbatch
git -C "$repo" show "$1:provenance/tools/dwarf_zoom_screen.py" > screen.py
echo "$1" > revision.txt
n=$2
case $n in
    256) ids=(1756883 1756982 1773528 1757092 1757165); mode=replay ;;
    512) if [[ $# == 7 ]]; then
             ids=("$3" "$4" "$5" "$6" "$7"); expected_rev=$1
             for id in "${ids[@]}"; do [[ $id =~ ^[0-9]+$ ]]; done
         else
             test "$#" = 2
             ids=(1774171 1774172 1774174 1774175 1774176)
             expected_rev=0a04ffba9b327e2f6ddc2991fc2d315137594d8b
         fi
         mode=cross ;;
    *) exit 2 ;;
esac
inputs=(catalog trace_all pair_check zoom_regions aperture)
aliases=(catalog trace pair regions aperture)
markers=(DWARF_CATALOG_${n}_VERIFIED DWARF_TRACE_${n}_VERIFIED DWARF_PAIR_${mode}_VERIFIED DWARF_REGIONS_${n}_VERIFIED DWARF_APERTURE_COMPLETE)
sha256sum screen.py > inputs.sha256
for i in "${!ids[@]}";do
    d=dwarf_${inputs[i]}_${ids[i]}
    grep -Fxq "${markers[i]}" "$base/$d/COMPLETE"
    if [[ $n == 256 ]];then
        cmp "$base/$d/artifacts.sha256" <(git -C "$repo" show "$1:provenance/results/$d/artifacts.sha256")
    else
        grep -Fxq "$expected_rev" "$base/$d/revision.txt"
    fi
    (cd "$base/$d";sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$base/$d"/{artifacts.sha256,revision.txt,COMPLETE} >> inputs.sha256
    ln -s "$base/$d/products" "${aliases[i]}"
done
sha256sum catalog/shortlist.csv trace/{groups.csv,centers.json} pair/{coverage,pairs}.csv regions/sizing.csv aperture/centres.csv >> inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB screen.py "$n" > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 screen.csv report.txt > artifacts.sha256
echo "DWARF_SCREEN_VERIFIED $n" > COMPLETE
