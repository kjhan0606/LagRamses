#!/bin/bash
#SBATCH --job-name=rar-qpp-birth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qpp_birth_census_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qpp_birth_census_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
stage=$2
case "$stage" in
    z84) qid=1793478; lid=1793479; num=2 ;;
    z71) qid=1793734; lid=1793735; num=3
        if [[ $# == 3 ]];then
            [[ $3 =~ ^[0-9]+$ && $3 != 1793735 ]]
            lid=$3
        fi ;;
    *) exit 2 ;;
esac
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qpp_birth_census.sbatch")
root=$base/analysis/qpp_birth_census_${stage}_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/qpp_birth_census.py" > census.py
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_epoch.py" > reader.py
parents=()
for model in q l; do
    id=$qid
    if [[ $model == l ]]; then id=$lid; fi
    dir=$base/runs/peak_qpp_p3_${stage}_${model}_$id
    (cd "$dir"
     if [[ $stage == z71 && $model == l && $lid != 1793735 ]];then
         git -C "$repo" show "$rev:provenance/tools/peak_qpp_half_check.sh" >"$root/half_check.sh"
         bash "$root/half_check.sh" "$rev"
         sha256sum "$root/half_check.sh" >>"$root/parents.sha256"
     else
         grep -Fxq "QPP_P3_${stage^^}_VERIFIED $model" COMPLETE
     fi
     sha256sum --strict --status -c artifacts.sha256 full.sha256)
    tag=$(printf '%05d' "$num")
    /home/kjhan/miniconda3/bin/python -IsB reader.py --particles "$dir/output_$tag/data_$tag.h5" > "particles_$model.json"
    parents+=("$dir")
    sha256sum "$dir"/{artifacts,full}.sha256 >> parents.sha256
done
/home/kjhan/miniconda3/bin/python -IsB census.py "${parents[@]}" "$num" > census.json
sha256sum revision.txt parents.sha256 census.py census.json reader.py particles_{q,l}.json > artifacts.sha256
echo "QPP_BIRTH_CENSUS $stage" > COMPLETE
