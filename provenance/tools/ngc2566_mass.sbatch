#!/bin/bash
#SBATCH --job-name=rar-ngc2566-mass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2566_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2566_mass_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
raw=/home/kjhan/BackUP/rar/data/ngc2566_unwise_20261221
src=provenance/tools
res=provenance/results
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc2566_mass_${SLURM_JOB_ID:?}
rev=${1:?Supply the source revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$src/ngc2566_mass.sbatch")
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" "$src"/{phangs_ring_screen,vla_angst_metadata,ngc2566_mass,ngc2566_unwise}.py \
  "$res"/phangs_v4_annuli/{annuli,sources}.csv "$res"/phangs_rings_1800866/matches.csv | tar -xf -
cat > inputs.sha256 <<EOF
9f154e466c9b85588ce26e0c43ae7d03692963e7cc20bf7ba0f5690fa3be0a7b  $raw/w1.tar.gz
31d66d16581b0f88ce4af1504043ea86b406f339143b2f4c8c9a874657dbccf8  $raw/psc.csv
EOF
sha256sum "$src"/*.py "$res"/*/*.csv >> inputs.sha256
sha256sum -c --status inputs.sha256
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB "$src/ngc2566_mass.py" "$res" .
srun /home/kjhan/miniconda3/bin/python -EsB "$src/ngc2566_unwise.py" "$raw" "$res" .
sha256sum -c --status inputs.sha256
sha256sum limits.csv fields.csv selection.csv coverage.csv psf.csv inputs.sha256 revision.txt job.sbatch > artifacts.sha256
echo COMPLETE > COMPLETE
