#!/bin/bash
#SBATCH --job-name=rar-lattice
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lattice_integral_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lattice_integral_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_lattice_integral.sbatch")
seed=peak_pilot_l14_1775743
out=$base/analysis/peak_lattice_integral_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/$seed" zoom
(cd zoom;grep -Fxq "PAIRED_L14_MEASURED" COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
for name in peak_lattice_integral lcdm_g434_trace_density;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/tools/peak_lattice_integral.cpp" > integral.cpp
g++ -std=c++11 -fPIC -O3 -shared integral.cpp -o integral.so
sha256sum integral.cpp integral.so *.py zoom/{summary.json,products.sha256} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_lattice_integral.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch contrast.tsv summary.json > artifacts.sha256
echo "LATTICE_INTEGRAL_VERIFIED" > COMPLETE
