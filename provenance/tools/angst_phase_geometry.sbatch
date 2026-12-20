#!/bin/bash
#SBATCH --job-name=rar-angst-geo
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_phase_geometry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_phase_geometry_%j.err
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
cmp "$0" <(show tools/angst_phase_geometry.sbatch)
out=$base/analysis/angst_phase_geometry_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Static 3D reference. VLA-ANGST integrated gas maps and S4G only. No measured rotation, no snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
meta=results/vla_angst_metadata
for name in vla_angst_metadata angst_phase angst_phase_geometry angst_field analyze_qumond_spherical_reference ngc2403_external_halo ngc2403_cpu512_radial_holdout;do
    show tools/$name.py >"$name.py"
done
for f in "$meta"/{s4g_inputs,screen,s4g_geometry}.csv results/angst_star_1763973/stars.csv results/angst_hi0_1763900/{maps,calibration}.csv results/angst_mass_1763960/masses.csv;do
    mkdir -p "provenance/$(dirname "$f")"
    show "$f" >"provenance/$f"
done
for file in profiles.csv beams.csv;do show results/vla_angst_light_1763831/$file >"$file";done
for f in artifacts.sha256 rays.npz;do show results/angst_plane_1764066/$f >old_$f;done
sed -n 's/  rays.npz$/  old_rays.npz/p' old_artifacts.sha256 |sha256sum --strict -c -
sha256sum revision.txt job.sbatch policy.txt *.py *.csv provenance/results/*/*.csv old_* >inputs.sha256
export MPLCONFIGDIR="$out/mpl"
py=/home/kjhan/miniconda3/bin/python
srun --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$py" -sBu angst_phase_geometry.py "provenance/$meta" "$root/data/vla_angst/s4g" "$root/data/vla_angst/hi_moment0_20261216"
"$py" -sB angst_phase_geometry.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json results.csv >artifacts.sha256
echo ANGST_PHASE_GEOMETRY_VERIFIED >COMPLETE
