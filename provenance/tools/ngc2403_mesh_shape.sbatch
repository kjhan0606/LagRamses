#!/bin/bash
#SBATCH --job-name=rar-mesh-shape
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_mesh_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_mesh_shape_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source_dir=$base/analysis/ngc2403_table2_1751183
root=$base/analysis/ngc2403_mesh_shape_$SLURM_JOB_ID
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc2403_mesh_shape.sbatch")
cd "$source_dir"
grep -Fxq 55ce5ffdb6eb0fd283cc8c149a2dbe56f134e21f revision.txt
grep -Fxq NGC2403_TABLE2_MESH_COMPLETE COMPLETE
sha256sum -c --status artifacts.sha256
sha256sum -c --status inputs.sha256
mkdir "$root"
cp mesh_0.{5,7}.json provenance/results/ngc2403_external_halo_1324385/{rings,halo}.csv "$root/"
cd "$root"
echo "$1" > revision.txt
cp "$0" job.sbatch
for name in mesh_shape joint_shape radial_contrast external_halo cpu512_radial_holdout; do
    git -C "$repo" show "$1:provenance/tools/ngc2403_$name.py" > "ngc2403_$name.py"
done
git -C "$repo" show "$1:provenance/results/ngc2403_joint_shape_1607059/joint_shape.csv" > joint_shape.csv
sha256sum *.py *.csv *.json revision.txt job.sbatch > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
/home/kjhan/miniconda3/bin/python -EB ngc2403_mesh_shape.py > summary.txt
sha256sum -c --status inputs.sha256
sha256sum resolution.csv summary.txt inputs.sha256 revision.txt job.sbatch > artifacts.sha256
echo NGC2403_MESH_SHAPE_COMPLETE > COMPLETE
