#!/bin/bash
#SBATCH --job-name=rar-shock-ref
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_shock_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_shock_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shock_compare.sbatch")
src=$base/runs/paired_shock_1761437
out=$base/analysis/paired_shock_compare_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
check(){
    (cd "$src"
     echo 'edaa2613cad1285bf882256cac0da5b5ca3e41b1fb68ebdf69769a786c50b6bb  stage.sha256'|sha256sum --status -c
     sha256sum --status -c stage.sha256 fields.sha256 parents.sha256
     for r in group{0..3};do
        grep -Fxq RAR_SHOCK_GROUP_VERIFIED "$r/COMPLETE"
        grep -Fxq 70b88deaaac19d960ff4666ef662b33365c7202c "$r/revision.txt"
        grep -Fq '1761455 ' "$r/allocation.txt"
        sha256sum --status -c "$r/inputs.sha256"
     done
     while read -r slot name lev box kind beta;do
        for n in 2 120;do
            (cd "$name/n$n";grep -Fxq VERIFIED COMPLETE;sha256sum --status -c artifacts.sha256)
        done
     done < cases.txt)
}
check
mkdir replay
git -C "$repo" show "$rev:provenance/tools/paired_shock_compare.py" > replay/paired_shock_compare.py
while read -r slot name lev box kind beta;do
    cp "$src/$name/n120/transport.npz" "replay/$name.npz"
done < "$src/cases.txt"
sha256sum "$src/stage.sha256" "$src"/group?/inputs.sha256 "$src"/*/n*/artifacts.sha256 > parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 replay/* > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs -c 'import numpy as np,sys;print(sys.version, np.__version__)' > versions.txt
(cd replay;"$py" -Bs paired_shock_compare.py) |tee report.txt
check
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 report.txt versions.txt replay/{collision,shear}.csv > artifacts.sha256
echo RAR_SHOCK_REFERENCE_VERIFIED > COMPLETE
