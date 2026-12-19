#!/bin/bash
#SBATCH --job-name=rar-qpp-operator
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_operator_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_operator_%j.err
set -Eeuo pipefail
module purge
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_operator.sbatch")
out=$base/analysis/peak_qpp_operator_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in peak_qpp_operator qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_qpp_moments_1790489/moments.json" > moments.json
for name in peak_reference_zoom_1781057 peak_qpp_zoom_1790373; do
    dir="$base/initial_conditions/$name"
    if [[ $name == peak_reference* ]];then site=l_PP;else site=q_PP;fi
    ln -s "$dir" "$site"
    cmp "$site/summary.json" <(git -C "$repo" show "$rev:provenance/results/$name/summary.json")
    cmp "$site/products.sha256" <(git -C "$repo" show "$rev:provenance/results/$name/products.sha256")
    (cd "$site";grep "ics/level_008/ic_" products.sha256 | sha256sum --strict --status -c -)
done
ln -s "$base/initial_conditions/peak_reference_ic_1781020" parent
cmp parent/artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/artifacts.sha256")
(cd parent;sha256sum --strict --status -c artifacts.sha256)
grep -Fxq fb3cd8c1a888c1841f1764438cab5b0547f3bdee parent/music_revision.txt
sha256sum job.sbatch revision.txt moments.json *.py {q,l}_PP/{products.sha256,summary.json} parent/{artifacts.sha256,music_revision.txt} > inputs.sha256
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB peak_qpp_operator.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo QPP_OPERATOR_MEASURED > COMPLETE
