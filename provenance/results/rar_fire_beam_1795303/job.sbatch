#!/bin/bash
#SBATCH --job-name=rar-fire-beam
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_beam_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_beam_%j.err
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
cmp "$0" <(show tools/rar_fire_beam.sbatch)
out=$base/rar_fire_beam_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "FIRE-2 Core beam. Public data only. No target velocities, no new snapshots or backups. 1 GiB disk allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt

show tools/rar_fire_beam.py >task.py
py=/home/kjhan/miniconda3/bin/python
src=$base/rar_p2_map_transfer_1795190
cmp "$src/artifacts.sha256" <(show results/rar_p2_map_transfer_1795190/artifacts.sha256)
(cd "$src";grep -Fxq BLIND_MAP_TRANSFER_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for f in DR1_counts DR2H_counts DR1_images;do ln -s "$src/$f" .;done
cp "$src"/{DR*.csv,rings.csv,summary.csv,fields.csv,*.py} .
# Sample the same frozen field solver more finely, including the three original radii.
grep -Fxq '    rings = np.arange(ring_count) + .5' rar_paper2_wallaby_force.py
sed 's/^    rings = np.arange(ring_count) + .5$/    rings = np.arange(1, 321) \/ 64./' rar_paper2_wallaby_force.py >dense.py
show tools/rar_fire_transfer.py >fixed.py
show results/rar_fire_suite_1795288/rings.csv >previous.csv
show results/rar_p2_map_sensitivity_1795210/residuals.csv >residuals.csv
get(){
    local d=results/rar_p2_$1 name=$2 dest=$3 hash
    show "$d/$name" >"$dest"
    hash=$(show "$d/artifacts.sha256" |awk -v f="$name" '$2==f{print $1}')
    [[ $hash =~ ^[0-9a-f]{64}$ ]]
    echo "$hash  $dest" >>inputs.sha256
}
get wallaby_nfw_1769197 contract.json contract.json
get wallaby_sps_1769118 stellar_mass_summary.csv stellar.csv
ln -s "$base/rar_p2_wallaby_nfw_1769197/draws.npz" draws.npz
show results/rar_p2_wallaby_nfw_1769197/artifacts.sha256 |grep -F '  draws.npz' >>inputs.sha256
for id in 1795254 1795255; do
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
sha256sum *.py *.csv policy.txt revision.txt job.sbatch hosts.txt "$src"/{inputs.sha256,artifacts.sha256} >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
export MPLCONFIGDIR=$out/mpl
env -u LD_LIBRARY_PATH "$py" -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum task.py dense.py policy.txt revision.txt job.sbatch inputs.sha256 hosts.txt progress.txt beam.csv checks.csv profile.csv beam.png beam.pdf >artifacts.sha256
echo J124433_BLIND_BEAM_VERIFIED >COMPLETE
