#!/bin/bash
#SBATCH --job-name=rar-zoom-mass-history
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_mass_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_mass_history_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
sample=$2
target=${sample%_z39}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_mass_history.sbatch")
out=$base/analysis/zoom_mass_history_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for file in zoom_mass_history zoom_paired_ages ramses_snapshot_units; do
    git -C "$repo" show "$rev:provenance/tools/$file.py" >"$file.py"
done
# Copy only the saved unit fields and the inventories measured at output.
stage_pair(){
    local phase=$1 marker=$2 index=$3 qid=$4 lid=$5 m path id
    for m in q l; do
        id=$qid
        if [[ $m == l ]]; then id=$lid; fi
        [[ $id =~ ^[0-9]+$ ]]
        path=$base/runs/${target}_${phase}_${m}_$id
        (cd "$path"
         grep -Fxq "${target^^}_${marker}_VERIFIED $m" COMPLETE
         sha256sum --strict --status -c artifacts.sha256
         awk -v name="output_$index/info_$index.txt" '$2==name{print; n++} END{if(n!=1)exit 1}' checkpoint.sha256 | sha256sum --strict --status -c -)
        mkdir -p "$phase/$m"
        cp "$path/output_$index/info_$index.txt" "$phase/$m/info_00001.txt"
        ln -s "$path/output_$index/data_$index.h5" "$phase/$m/data_00001.h5"
        cp "$path/summary.json" "$phase/$m/"
        sha256sum "$path"/{artifacts,checkpoint}.sha256 >>parents.sha256
    done
    phases+=("$phase")
}
phases=()
case $sample in
    control)
        ref=$base/analysis/g434_extend_check_1804791
        src=$base/analysis/zoom_epoch_control_1801898
        for path in "$ref" "$src"; do
            (cd "$path" && sha256sum --strict --status -c artifacts.sha256)
            sha256sum "$path/artifacts.sha256" >>parents.sha256
        done
        for m in q l; do
            mkdir -p "control/$m"
            cp "$ref/$m/control_info.txt" "control/$m/info_00001.txt"
            id=1793478
            if [[ $m == l ]]; then id=1793479; fi
            ln -s "$base/runs/peak_qpp_p3_z84_${m}_$id/output_00002/data_00002.h5" "control/$m/data_00001.h5"
            cp "$src/$m.json" "control/$m/summary.json"
        done
        phases=(control) ;;
    g434_z39|g470_z39)
        test "$#" = 6
        stage_pair step621 STEP621 00004 "$3" "$4"
        stage_pair z39 Z39 00005 "$5" "$6" ;;
    g451_z39)
        stage_pair step621 STEP621 00004 1804835 1804836
        [[ $# -ge 2 && $# -le 4 && "${3:-1907888}" =~ ^[1-9][0-9]*$ &&
           "${4:-1804895}" =~ ^[1-9][0-9]*$ && ${3:-1907888} != "${4:-1804895}" ]]
        stage_pair z39 Z39 00005 "${3:-1907888}" "${4:-1804895}" ;;
    g451)
        stage_pair epoch EPOCH 00001 1801899 1801900
        stage_pair resume RESUMED 00002 1802555 1802556
        stage_pair extend EXTENDED 00003 1804769 1804770
        stage_pair step621 STEP621 00004 1804835 1804836 ;;
    *) exit 2 ;;
esac
/home/kjhan/miniconda3/bin/python -sB zoom_mass_history.py "$sample" "${phases[@]}" >result.json
sha256sum --strict --status -c parents.sha256
sha256sum *.py job.sbatch revision.txt parents.sha256 */*/{info_00001.txt,summary.json} result.json >artifacts.sha256
echo "$sample MASS_HISTORY_VERIFIED" >COMPLETE
