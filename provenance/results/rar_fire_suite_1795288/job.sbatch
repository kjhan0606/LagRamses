#!/bin/bash
#SBATCH --job-name=rar-fire-suite
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_suite_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_suite_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_suite.sbatch)
out=$base/rar_fire_suite_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "FIRE-2 Core suite. Public data only. No target velocities, no new snapshots or backups. 1 GiB disk allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt

show tools/rar_fire_transfer.py >task.py
cmp task.py <(show results/rar_fire_transfer_1795267/task.py)
show tools/rar_fire_suite.py >figure.py
for file in rings joint native;do
    show "results/rar_fire_transfer_1795267/$file.csv" >"first_$file.csv"
done
py=/home/kjhan/miniconda3/bin/python
get(){
    local d=results/rar_p2_$1 name=$2 dest=$3 hash
    show "$d/$name" >"$dest"
    hash=$(show "$d/artifacts.sha256" |awk -v f="$name" '$2==f{print $1}')
    [[ $hash =~ ^[0-9a-f]{64}$ ]]
    echo "$hash  $dest" >>inputs.sha256
}
get wallaby_nfw_1769197 contract.json contract.json
get wallaby_nfw_1769197 halo_summary.csv halo.csv
get wallaby_sps_1769118 stellar_mass_summary.csv stellar.csv
get map_transfer_1795190 fields.csv fields.csv
get map_transfer_1795190 summary.csv summary.csv
ln -s "$base/rar_p2_wallaby_nfw_1769197/draws.npz" draws.npz
show results/rar_p2_wallaby_nfw_1769197/artifacts.sha256 |grep -F '  draws.npz' >>inputs.sha256
shift
test "$#" -gt 0
for id in "$@"; do
    [[ $id =~ ^[0-9]+$ ]]
    d=rar_fire_profile_$id
    ln -s "$base/$d" "$d"
    cmp "$d/artifacts.sha256" <(show results/$d/artifacts.sha256)
    (cd "$d";grep -Fxq "FIRE_CORE_CLEAN_RADII $(cat name.txt) $(cat coverage.txt)" COMPLETE
     grep -Fxq d091cfdaabebdf43149465aa71ee602e2f2e7dbf revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    echo "$d" >>hosts.txt
    sha256sum "$d"/{host.json,enclosed.npz,artifacts.sha256} >>inputs.sha256
done
sha256sum *.py first_*.csv policy.txt revision.txt job.sbatch hosts.txt >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
env -u LD_LIBRARY_PATH "$py" -IsB task.py >progress.txt
export MPLCONFIGDIR=$out/mpl
env -u LD_LIBRARY_PATH "$py" -IsB figure.py
sha256sum --strict --status -c inputs.sha256
sha256sum *.py j124433.csv j124433.pdf j124433.png policy.txt revision.txt job.sbatch inputs.sha256 hosts.txt progress.txt rings.csv joint.csv native.csv >artifacts.sha256
echo FIRE_CORE_SUITE_BLIND >COMPLETE
