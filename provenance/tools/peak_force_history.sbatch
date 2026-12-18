#!/bin/bash
#SBATCH --job-name=rar-force-hist
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_history_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_force_history_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_force_history.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_force_history.py" > compare.py
sha256sum compare.py job.sbatch revision.txt > inputs.sha256
for pair in zoomq:peak_cut13_series_1778781 zoomn:peak_cut13_series_1778798 uniformq:peak_parent_qepoch_minmod_1774530 uniformn:peak_parent_nepoch_minmod_1774584 longq:peak_long_retry_1778502 longn:peak_parent_nepoch_minmod_long_1778487;do
    key=${pair%:*}
    ln -s "$base/runs/${pair#*:}" "$key"
    (cd "$key";sha256sum --strict --status -c inputs.sha256
        if [[ $key != zoom* ]];then
            file=artifacts.sha256
            if [[ $key == longq ]];then file=logs.sha256;fi
            grep '  rank_0.log$' "$file" |sha256sum --strict --status -c -
        fi)
    sha256sum "$key/inputs.sha256" >>inputs.sha256
done
for key in zoom uniform long;do
    cmp "${key}n/effective.nml" <(sed 's/use_mond=.true./use_mond=.false./' "${key}q/effective.nml")
    cmp <(grep '  ic[0-9]' "${key}q/inputs.sha256") <(grep '  ic[0-9]' "${key}n/inputs.sha256")
done
cmp zoomq/ramses_final3d zoomn/ramses_final3d
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB compare.py > prefixes.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 prefixes.sha256 history.csv > artifacts.sha256
echo FORCE_HISTORY_VERIFIED > COMPLETE
