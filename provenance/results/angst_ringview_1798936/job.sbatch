#!/bin/bash
#SBATCH --job-name=rar-angst-ringview
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_ringview_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_ringview_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/angst_ringview.sbatch)
out=$base/analysis/angst_ringview_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Projection and pressure tests. VLA-ANGST integrated gas maps and S4G only. No measured rotation, no snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in vla_angst_metadata angst_beam angst_ringview ngc2403_external_halo ngc2403_cpu512_radial_holdout;do
    show tools/$name.py >"$name.py"
done
for f in screen s4g_geometry;do show results/vla_angst_metadata/$f.csv >"$f.csv";done
for spec in angst_hi0_1763900/{calibration,maps}.csv vla_angst_light_1763831/beams.csv angst_pressure_1764029/pressure.csv angst_plane_176406{6,7}/{planes.npz,fields.csv,rays.npz};do
    key=${spec%/*}
    f=${spec##*/}
    mkdir -p "$key"
    show results/"$spec" >"$spec"
    show results/"$key"/artifacts.sha256 |awk -v f="$f" -v k="$key" '$2==f{print $1"  "k"/"f}'|sha256sum --strict --status -c -
done
export MPLCONFIGDIR="$out/mpl"
sha256sum revision.txt job.sbatch policy.txt *.py *.csv */*.csv */*.npz >inputs.sha256
/home/kjhan/miniconda3/bin/python -sBu angst_ringview.py "$root/data/vla_angst/hi_moment0_20261216" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json projected.csv support.csv >artifacts.sha256
echo ANGST_RINGVIEW_VERIFIED >COMPLETE
