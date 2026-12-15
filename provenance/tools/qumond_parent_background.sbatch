#!/bin/bash
#SBATCH --job-name=rar-bg-lattice
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/parent_bg_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/parent_bg_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/camb_l512_1269774
src=$base/analysis/q_camb_thermo_1757359
out=$base/analysis/parent_bg_${SLURM_JOB_ID:?}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_parent_background.sbatch")
verify() {
    (cd "$src"
     echo "42a0c6177c8c073568235f6a06cd5b167672b89132d69d3922f69d5536436a90  artifacts.sha256"|sha256sum --status -c
     sha256sum --status -c artifacts.sha256)
    (cd "$build"
     echo "80f1c00e1eec8a7ece819b762a2c4a5d7fd70b385bd4397d93b15088d3de7ee0  source/camb/camblib.so"|sha256sum --status -c
     sha256sum --status -c artifacts.sha256)
}
verify
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "z49 GR transfer convergence only, 256 MiB, free=$free, no GRAFIC or RAMSES dumps" > policy.txt
for tool in qumond_parent_background qumond_camb_thermo_probe;do
    git -C "$repo" show "$rev:provenance/tools/$tool.py" > "$tool.py"
done
sha256sum "$src/artifacts.sha256" "$build/source/camb/camblib.so" > parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 *.py > inputs.sha256
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$build/source"
py=/home/kjhan/miniconda3/bin/python3
run() {
    srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" -B qumond_parent_background.py "$@"
}
run analyze "$src" 1 > original.log 2>&1
sha256sum inputs.sha256 parent_1.{csv,json} > baseline.sha256
for factor in 2 4;do
    for name in coarse coarse_fixed;do
        run solve "$name" "$factor" > "${name}_$factor.log" 2>&1
        grep -Fq "$build/source/camb/__init__.py" "${name}_$factor/settings.json"
    done
    run analyze "$src" "$factor" > "check_$factor.log" 2>&1
    sha256sum parent_"$factor".{csv,json} {coarse,coarse_fixed}_"$factor"/{settings.json,samples.npz} > "boost_$factor.sha256"
done
verify
sha256sum --status -c baseline.sha256 inputs.sha256 boost_*.sha256
sha256sum baseline.sha256 boost_*.sha256 *.log > artifacts.sha256
echo PARENT_LINEAR_DIAGNOSTIC > COMPLETE
