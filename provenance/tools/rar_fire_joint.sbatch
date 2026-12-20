#!/bin/bash
#SBATCH --job-name=rar-fire-joint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_joint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_joint_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_joint.sbatch)
out=$base/rar_fire_joint_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "J124433 blind analysis. Existing mass profiles only. No observed speeds, snapshots or backups. 1 GiB allowance." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/rar_fire_joint.py >joint.py
parent=rar_fire_beam_1795303
src=$base/$parent
cmp "$src/artifacts.sha256" <(show "results/$parent/artifacts.sha256")
(cd "$src";grep -Fxq J124433_BLIND_BEAM_VERIFIED COMPLETE
 grep -Fxq 959a692123ac241e18f13a8bcda6c71442a0dab2 revision.txt
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for f in "$src"/*.py "$src"/{profile.csv,beam.csv,DR1_maps.csv,DR1_geo.csv,contract.json,draws.npz,stellar.csv};do
    ln -s "$f" .
done
sha256sum *.py *.csv draws.npz contract.json job.sbatch revision.txt policy.txt "$src"/{artifacts.sha256,inputs.sha256} >inputs.sha256
for id in 1795254 1795255 1795256 1795257 1795258;do
    d=rar_fire_profile_$id
    ln -s "$base/$d" .
    cmp "$d/artifacts.sha256" <(show "results/$d/artifacts.sha256")
    (cd "$d";grep -Fxq "FIRE_CORE_CLEAN_RADII $(cat name.txt) $(cat coverage.txt)" COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    echo "$d" >>hosts.txt
    sha256sum "$d"/{host.json,enclosed.npz,artifacts.sha256} >>inputs.sha256
done
sha256sum hosts.txt >>inputs.sha256
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB joint.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum joint.py policy.txt job.sbatch revision.txt inputs.sha256 hosts.txt progress.txt native.csv joint.csv comparison.csv >artifacts.sha256
echo J124433_JOINT_VERIFIED >COMPLETE
