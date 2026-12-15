#!/bin/bash
#SBATCH --job-name=rar-interp-r
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_interp_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_interp_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_interp_replay.sbatch")
src=$base/runs/paired_interp_mesh_9c9ee995c9b3
prior=$base/analysis/paired_interp_compare_1761325
root=$base/analysis/paired_interp_replay_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
check() {
    (cd "$prior"
     echo '170e70731c168f4edc040da2b4dce0cd17b9cb2089c8076e7d5ada4de1486914  artifacts.sha256'|sha256sum --status -c
     sha256sum --status -c inputs.sha256 parents.sha256 artifacts.sha256
     grep -Fxq RAR_INTERPOLATION_VERIFIED COMPLETE)
    (cd "$src"
     echo 'a60e20f529289125a69b94b40302200e16ab302424ef9c1a14de7fb2ad1145b5  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 parents.sha256
     for tag in unit16 unit32;do
        grep -Fxq INTERPOLATION_CHECKED "$tag/COMPLETE"
        sha256sum --status -c "$tag"/{inputs,outputs}.sha256
        for n in 2 60;do
            (cd "$tag/n$n";sha256sum --status -c artifacts.sha256;grep -Fq '1761349 ' launch.txt)
        done
     done)
}
check
sha256sum "$prior"/{inputs,artifacts}.sha256 "$src"/{stage.sha256,*/outputs.sha256} > parents.sha256
mkdir replay
cp "$prior/replay"/{*.py,*.npz,*.json} replay/
for n in 16 32;do
    cp "$src/unit$n/n60/endpoint.npz" "replay/unit$n.npz"
    cp "$src/unit$n/n60/audit.json" "replay/unit$n.json"
    git -C "$repo" show "$rev:provenance/results/paired_dual64_1760123/replay/compact/${n}_unit.npz" > "replay/${n}_unit.npz"
done
git -C "$repo" show "$rev:provenance/tools/paired_interp_replay.py" > replay/paired_interp_replay.py
sha256sum job.sbatch revision.txt parents.sha256 replay/* > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs -c 'import numpy as np, sys;print(sys.version, np.__version__)' > versions.txt
(cd replay
 "$py" -Bs paired_entropy.py > entropy.txt
 cmp entropy.csv "$prior/replay/entropy.csv"
 "$py" -Bs paired_interp_compare.py > comparison.txt
 cmp comparison.csv "$prior/replay/comparison.csv"
 "$py" -Bs paired_interp_replay.py)|tee report.txt
check
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 versions.txt report.txt replay/*.csv replay/*.txt > artifacts.sha256
echo RAR_INTERP_MESH_REPLAY_VERIFIED > COMPLETE
