#!/bin/bash
#SBATCH --job-name=rar-fire-blank
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_cube_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_cube_%j.err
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
cmp "$0" <(show tools/rar_fire_blank.sbatch)
out=$base/rar_fire_blank_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "J124433 blind analysis. Integrated intensity, channel counts, noise catalogue and mass profiles. Only off-source control pixels. No target velocities, snapshots or backups. 1 GiB allowance." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/rar_fire_cube.py >forecast.py
show tools/rar_fire_off.py >noise.py
show tools/rar_fire_blank.py >sensitivity.py
show tools/rar_wallaby_mom0_fetch.py >archive.py
for key in rar_fire_sky_1795532 rar_fire_off_1795536 rar_fire_cube_1795507; do
    d=$base/$key
    cmp "$d/artifacts.sha256" <(show "results/$key/artifacts.sha256")
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$base"/rar_fire_sky_1795532/{placements.csv,weights.npz} .
cp "$base"/rar_fire_off_1795536/fields.csv controls.csv
cp "$base"/rar_fire_off_1795536/noise.json .
cp "$base"/rar_fire_cube_1795507/test.csv previous.csv
cmp forecast.py "$base"/rar_fire_cube_1795507/forecast.py
cmp noise.py "$base"/rar_fire_off_1795536/noise.py
show tools/rar_paper2_wallaby_mock_velocity.py >instrument.py
parent=rar_fire_beam_1795303
src=$base/$parent
cmp "$src/artifacts.sha256" <(show "results/$parent/artifacts.sha256")
(cd "$src";grep -Fxq J124433_BLIND_BEAM_VERIFIED COMPLETE
 grep -Fxq 959a692123ac241e18f13a8bcda6c71442a0dab2 revision.txt
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for f in "$src"/*.py "$src"/{profile.csv,rings.csv,summary.csv,DR1*.csv,contract.json,draws.npz,stellar.csv,DR1_counts,DR1_images};do
    ln -s "$f" .
done
sha256sum weights.npz noise.json *.py *.csv draws.npz contract.json job.sbatch revision.txt policy.txt "$src"/{artifacts.sha256,inputs.sha256} >inputs.sha256
for id in 1795254 1795255;do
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
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB sensitivity.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum forecast.py policy.txt job.sbatch revision.txt inputs.sha256 hosts.txt progress.txt native.csv instrument.py sensitivity.py summary.json sensitivity.csv observed.npz >artifacts.sha256
echo J124433_BLANK_VERIFIED >COMPLETE
