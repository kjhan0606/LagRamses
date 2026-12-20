#!/bin/bash
#SBATCH --job-name=rar-fire-qtest
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qtest_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qtest_%j.err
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
cmp "$0" <(show tools/rar_fire_qtest.sbatch)
out=$base/rar_fire_qtest_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "J124433 blind analysis. Integrated intensity, channel counts, noise catalogue and mass profiles. No observed speeds, snapshots or backups. 1 GiB allowance." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/rar_fire_cube.py >forecast.py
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
sha256sum *.py *.csv draws.npz contract.json job.sbatch revision.txt policy.txt "$src"/{artifacts.sha256,inputs.sha256} >inputs.sha256
for d in rar_fire_profile_1795254 rar_fire_profile_1795255 rar_fire_qmass_1795685;do
    ln -s "$base/$d" .
    if [[ $d == rar_fire_qmass_1795685 ]];then
        grep -Fxq a77de7cac3d6d5491f8f5e8c34330ab3ff05940e "$d/revision.txt"
        grep -Fxq m11q_res880 "$d/name.txt"
        cmp "$d/mass.py" <(show tools/rar_fire_qmass.py)
        cmp "$d/job.sbatch" <(show tools/rar_fire_qmass.sbatch)
        cmp "$d/metadata.json" <(show results/rar_fire_qprobe_1795679/metadata.json)
    else
        cmp "$d/artifacts.sha256" <(show "results/$d/artifacts.sha256")
    fi
    (cd "$d";grep -Fxq "FIRE_CORE_CLEAN_RADII $(cat name.txt) $(cat coverage.txt)" COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    echo "$d" >>hosts.txt
    sha256sum "$d"/{host.json,enclosed.npz,artifacts.sha256} >>inputs.sha256
done
for key in rar_fire_blank_1795544 rar_fire_sky_1795532 rar_fire_mixture_1795648;do
    root=$base/$key
    cmp "$root/artifacts.sha256" <(show results/$key/artifacts.sha256)
    (cd "$root";sha256sum --strict --status -c artifacts.sha256)
done
cp "$base"/rar_fire_blank_1795544/observed.npz .
cp "$base"/rar_fire_blank_1795544/summary.json .
cp "$base"/rar_fire_sky_1795532/{weights.npz,placements.csv} .
cp "$base"/rar_fire_mixture_1795648/{shape.py,mixture.py} .
show tools/rar_fire_qtest.py >qtest.py
sha256sum hosts.txt *.py observed.npz weights.npz placements.csv summary.json >>inputs.sha256
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB qtest.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum forecast.py policy.txt job.sbatch revision.txt inputs.sha256 hosts.txt progress.txt native.csv instrument.py shape.py mixture.py qtest.py split.json scores.csv aggregate.csv >artifacts.sha256
echo J124433_M11Q_VERIFIED >COMPLETE
