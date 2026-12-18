#!/bin/bash
#SBATCH --job-name=rar-l-heat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lcdm_heat_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_lcdm_heat_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_lcdm_heat.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_oct_energy ramses_snapshot_units peak_lcdm_heat;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py job.sbatch revision.txt > inputs.sha256
pairs=(l:1774585 lfine:1775998)
if [[ $# == 2 ]];then [[ $2 =~ ^[0-9]+$ ]];pairs+=(ltight:$2);fi
for pair in "${pairs[@]}";do
    k=${pair%:*}
    ln -s "$base/runs/peak_parent_lepoch_${pair#*:}" "$k"
    (cd "$k";grep -Eq '^LCDM100_(EPOCH|SIXTEENTH)_VERIFIED$' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$k/ramses_final3d" l/ramses_final3d
    cmp <(grep '  ic8/' "$k/inputs.sha256") <(grep '  ic8/' l/inputs.sha256)
    sha256sum "$k"/{inputs.sha256,artifacts.sha256,summary.json} >>inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_lcdm_heat.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo LCDM_HEAT_VERIFIED > COMPLETE
