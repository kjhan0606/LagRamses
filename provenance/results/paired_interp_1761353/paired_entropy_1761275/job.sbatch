#!/bin/bash
#SBATCH --job-name=rar-entropy
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_entropy_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_entropy_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_entropy.sbatch")
root=$base/analysis/paired_entropy_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/paired_entropy.py" > paired_entropy.py
src=provenance/results/paired_dual64_1760123
git -C "$repo" show "$rev:$src/replay/audit.json" > audit.json
echo 'f60dd6c4fc84b498b7e156d39835fbe4d4a7ab92685c967dc02fc3c208d2b085  audit.json'|sha256sum --status -c
for grid in 16 32 64;do
    old=$base/runs/paired_dual_from_1758466
    arc=small
    if [[ $grid == 64 ]];then old=$base/runs/paired_dual_mass_1760088; arc=mass;fi
    for key in zero unit;do
        case=$key$grid
        git -C "$repo" show "$rev:$src/$arc/$case/raw.sha256" > "$case.sha256"
        (cd "$old";sha256sum --status -c "$root/$case.sha256")
        file=$old/$case/run/entropy.bin
        ln -s "$file" "$case.bin"
        sha256sum "$file" >> parents.sha256
    done
done
sha256sum job.sbatch revision.txt paired_entropy.py audit.json {unit,zero}*.sha256 parents.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs -c 'import numpy as np, sys;print(sys.version, np.__version__)' > versions.txt
"$py" -Bs paired_entropy.py extract |tee report.txt
mkdir replay
(cd replay;cp ../{paired_entropy.py,audit.json,endpoints.npz} .;"$py" -Bs paired_entropy.py > replay.txt;cmp entropy.csv ../entropy.csv)
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 versions.txt report.txt entropy.csv endpoints.npz replay/replay.txt > artifacts.sha256
echo RAR_ENTROPY_VERIFIED > COMPLETE
