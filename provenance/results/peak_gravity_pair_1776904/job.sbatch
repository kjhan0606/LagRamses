#!/bin/bash
#SBATCH --job-name=rar-gravity-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gravity_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gravity_pair_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_gravity_pair.sbatch")
out=$base/peak_gravity_pair_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for b in l q;do
    if [[ $b == l ]];then id=$2;else id=$3;fi
    [[ $id =~ ^[0-9]+$ ]]
    src=$base/peak_aperture_gravity_$id
    (cd "$src";grep -Fxq APERTURE_GRAVITY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    mkdir "$b"
    cp "$src"/{summary.json,gravity.tsv,target.json,source.txt} "$b/"
    echo "$src" >> sources.txt
done
cmp l/target.json q/target.json
git -C "$repo" show "$rev:provenance/tools/peak_gravity_pair.py" > compare.py
sha256sum job.sbatch *.txt compare.py l/* q/* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB compare.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json paired.tsv > artifacts.sha256
echo GRAVITY_PAIR_VERIFIED > COMPLETE
