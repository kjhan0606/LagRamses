#!/bin/bash
#SBATCH --job-name=rar-ddo52-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_mass_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_mass_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_mass_audit.sbatch")
root=$base/analysis/ddo52_mass_audit_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" |tail -1)" -gt 67108864
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ddo52_mass_audit.py" > ddo52_mass_audit.py
for run in ml table2;do
    id=1759549; version=e6aed47dc4f8882e23e43c512f6f991a9afe2482
    if [[ $run == table2 ]];then id=1759605; version=450a016b4769d3dabe062f27ebade2ca7098b8cf;fi
    for i in 0 1;do
        path=$base/analysis/ddo52_${run}_${id}_${i}
        d=${run}_${i}
        (cd "$path";grep -Fxq DDO52_ML_FIELDS_COMPLETE COMPLETE;grep -Fxq "$version" revision.txt
         sha256sum --status -c artifacts.sha256 inputs.sha256)
        mkdir "$d"
        cp "$path"/{artifacts.sha256,revision.txt,output_policy.txt,analysis.log,job.sbatch,COMPLETE,inputs.sha256,{rings,shape}_{256,512}.csv} "$d/"
        (cd "$d";sha256sum --status -c artifacts.sha256)
        cp "$path"/provenance/tools/ddo52_mass_shape.py "$d/"
    done
done
find ml_* table2_* job.sbatch revision.txt ddo52_mass_audit.py -type f -print0 |sort -z|xargs -0 sha256sum > verify.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB ddo52_mass_audit.py > checks.txt
sha256sum --status -c verify.sha256
sha256sum verify.sha256 checks.txt summary.csv predictions.csv results.json > artifacts.sha256
echo THREE_RING_MASS_AUDIT_PASSED > COMPLETE
