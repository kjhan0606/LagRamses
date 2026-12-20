#!/bin/bash
#SBATCH --job-name=rar-angst-radial
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_radial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_radial_%j.err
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
cmp "$0" <(show tools/angst_radial.sbatch)
out=$base/analysis/angst_radial_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Static 3D reference. VLA-ANGST integrated gas maps and S4G only. No measured rotation, no snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
meta=results/vla_angst_metadata
for name in vla_angst_metadata angst_radial angst_field analyze_qumond_spherical_reference ngc2403_external_halo ngc2403_cpu512_radial_holdout;do
    show tools/$name.py >"$name.py"
done
for f in "$meta"/{s4g_inputs,screen,s4g_geometry}.csv results/angst_star_1763973/stars.csv results/angst_hi0_1763900/{maps,calibration}.csv results/angst_mass_1763960/masses.csv;do
    mkdir -p "provenance/$(dirname "$f")"
    show "$f" >"provenance/$f"
done
for file in profiles.csv beams.csv;do show results/vla_angst_light_1763831/$file >"$file";done
for spec in angst_orient_1764027/fields.csv angst_orient_1764028/fields.csv angst_phase_geometry_1798365/results.csv vla_angst_light_1763831/beams.csv;do
    key=${spec%/*}
    f=${spec##*/}
    show results/"$spec" >old_"$key".csv
    show results/"$key"/artifacts.sha256 |awk -v f="$f" -v k="$key" '$2==f{print $1"  old_"k".csv"}'|sha256sum --strict -c -
done
cmp beams.csv old_vla_angst_light_1763831.csv
sha256sum revision.txt job.sbatch policy.txt *.py *.csv provenance/results/*/*.csv >inputs.sha256
export MPLCONFIGDIR="$out/mpl"
py=/home/kjhan/miniconda3/bin/python
srun --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$py" -sBu angst_radial.py "provenance/$meta" "$root/data/vla_angst/s4g" "$root/data/vla_angst/hi_moment0_20261216"
"$py" -sB angst_radial.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json pairs.csv exact.csv intervals.csv >artifacts.sha256
echo ANGST_RADIAL_VERIFIED >COMPLETE
