#!/bin/bash
#SBATCH --job-name=rar-int-check
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_interp_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_interp_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_interp_compare.sbatch")
old=$base/analysis/paired_entropy_1761275
src=$base/runs/paired_interp_e8552f1b74cf
root=$base/analysis/paired_interp_compare_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
check(){
    (cd "$old";grep -Fxq RAR_ENTROPY_VERIFIED COMPLETE
     echo '4caaac05de35444d7988dbc0b6184865e8503fabf3d65da19a31aaaac1117627  artifacts.sha256'|sha256sum --status -c
     sha256sum --status -c inputs.sha256 artifacts.sha256 parents.sha256)
    (cd "$src"
     echo '17fdf30d7d09b4f30584407e00e8cda284a80eb79120ca1c54fe82d01d632204  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     for tag in zero1 unit1 zero2 unit2;do
        grep -Fxq INTERPOLATION_CHECKED "$tag/COMPLETE"
        sha256sum --status -c "$tag"/{inputs,outputs}.sha256
        for n in 2 60;do (cd "$tag/n$n";sha256sum --status -c artifacts.sha256;grep -Fq '1761302 ' launch.txt);done
     done)
}
check
sha256sum "$old"/{inputs,artifacts}.sha256 "$src"/{stage.sha256,*/outputs.sha256} > parents.sha256
mkdir replay
cp "$old"/{audit.json,endpoints.npz,paired_entropy.py,entropy.csv} replay/
for tag in zero1 unit1 zero2 unit2;do cp "$src/$tag/n60/audit.json" "replay/$tag.json";done
for name in zero unit;do
    git -C "$repo" show "$rev:provenance/results/paired_dual64_1760123/replay/compact/64_$name.npz" > "replay/64_$name.npz"
done
git -C "$repo" show "$rev:provenance/tools/paired_interp_compare.py" > replay/paired_interp_compare.py
sha256sum job.sbatch revision.txt parents.sha256 replay/* > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
export PYTHONDONTWRITEBYTECODE=1
(cd replay;PYTHONPATH="$src/unit1/execution/provenance/tools:$src/unit1/execution/tests:$base/runs/paired_growth_from_1757679/source/provenance/tools:$base/runs/paired_growth_from_1757679/source/tests" "$py" -B paired_interp_compare.py "$src") |tee report.txt
mkdir independent
(cd independent
 cp ../replay/{*.py,*.json,*.npz} .
 "$py" -Bs paired_entropy.py > entropy.txt
 cmp entropy.csv ../replay/entropy.csv
 "$py" -Bs paired_interp_compare.py > verification.txt
 cmp comparison.csv ../replay/comparison.csv
 cmp verification.txt ../report.txt)
check
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 report.txt replay/*.npz replay/comparison.csv independent/verification.txt > artifacts.sha256
echo RAR_INTERPOLATION_VERIFIED > COMPLETE
