#!/bin/bash
#SBATCH --job-name=rar-parent-resume
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/parent_resume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/parent_resume_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/camb_l512_1269774
src=$base/analysis/q_camb_thermo_1757359
out=$base/analysis/parent_resume_${SLURM_JOB_ID:?}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_parent_resume.sbatch")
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
prev=$base/analysis/parent_bg_1758503
cat > previous.sha256 <<'HASHES'
8b8dc24462e03005916d6c66a7ab3af9884f33242b2e4209e006870ee31fc285  baseline.sha256
3efb55943f04610cc07cf4a892c831570f0d2ac5177b6adc89c35604e5e5ad37  inputs.sha256
249e4410f9c7502098442ca239e664855aea27c2ba1945279edfc868ec4b91b3  coarse_2/settings.json
10e68facbbb2e852867098472f0e7c891b006f8492697f5928db37cc66a9da13  coarse_2/samples.npz
6d7cae26cdab20d7a1d0abeba3070a232da4038f80c8fd6d4f8a07f36dc37f67  coarse_fixed_2/settings.json
bafc80a1038c9536f2a4c1589c670bb23159bec9109ea28388dfd09be05e9901  coarse_fixed_2/samples.npz
HASHES
(cd "$prev";sha256sum --status -c "$out/previous.sha256" inputs.sha256 baseline.sha256)
cmp qumond_camb_thermo_probe.py "$prev/qumond_camb_thermo_probe.py"
cp -r "$prev"/{coarse,coarse_fixed}_2 .
run analyze "$src" 1 > original.log 2>&1
cmp parent_1.csv "$prev/parent_1.csv"
cmp parent_1.json "$prev/parent_1.json"
sha256sum inputs.sha256 parent_1.{csv,json} > baseline.sha256
for factor in 2 4;do
    for name in coarse coarse_fixed;do
        if [[ $factor == 4 ]]; then
            run solve "$name" "$factor" > "${name}_$factor.log" 2>&1
        else
            cp "$prev/${name}_$factor.log" .
        fi
        grep -Fq "$build/source/camb/__init__.py" "${name}_$factor/settings.json"
    done
    run analyze "$src" "$factor" > "check_$factor.log" 2>&1
    sha256sum parent_"$factor".{csv,json} {coarse,coarse_fixed}_"$factor"/{settings.json,samples.npz} > "boost_$factor.sha256"
done
verify
sha256sum --status -c baseline.sha256 inputs.sha256 boost_*.sha256
sha256sum previous.sha256 baseline.sha256 boost_*.sha256 *.log > artifacts.sha256
echo PARENT_LINEAR_DIAGNOSTIC > COMPLETE
