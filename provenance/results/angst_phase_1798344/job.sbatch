#!/bin/bash
#SBATCH --job-name=rar-angst-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=56G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_phase_%j.err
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
cmp "$0" <(show tools/angst_phase.sbatch)
out=$base/analysis/angst_phase_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Static 3D reference. VLA-ANGST integrated gas maps and S4G only. No measured rotation, no snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
meta=results/vla_angst_metadata
for name in vla_angst_metadata angst_phase angst_field analyze_qumond_spherical_reference ngc2403_external_halo ngc2403_cpu512_radial_holdout;do
    show tools/$name.py >"$name.py"
done
for f in "$meta"/{s4g_inputs,screen,s4g_geometry}.csv results/angst_star_1763973/stars.csv results/angst_hi0_1763900/{maps,calibration}.csv results/angst_mass_1763960/masses.csv;do
    mkdir -p "provenance/$(dirname "$f")"
    show "$f" >"provenance/$f"
done
for file in profiles.csv beams.csv;do show results/vla_angst_light_1763831/$file >"$file";done
for id in 1763985 1763986 1763987;do
    mkdir "$id"
    for file in artifacts.sha256 mode.txt fields.csv rays.npz;do show results/angst_field_$id/$file >"$id/$file";done
    (cd "$id";grep -E '  (rays.npz|mode.txt|fields.csv)$' artifacts.sha256 | sha256sum --strict -c -)
done
export MPLCONFIGDIR="$out/mpl"
sha256sum revision.txt job.sbatch policy.txt *.py *.csv provenance/results/*/*.csv 176398?/* >inputs.sha256
/home/kjhan/miniconda3/bin/python -sBu angst_phase.py "provenance/$meta" "$root/data/vla_angst/s4g" "$root/data/vla_angst/hi_moment0_20261216" >progress.txt
grep -Fxq ANGST_PHASE_VERIFIED progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json rings.csv curvature.csv progress.txt >artifacts.sha256
echo ANGST_PHASE_VERIFIED >COMPLETE
