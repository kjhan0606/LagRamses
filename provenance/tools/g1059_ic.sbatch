#!/bin/bash
#SBATCH --job-name=rar-g1059-l11
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g1059_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g1059_ic_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
src=$base/lcdm_g434_enclosing_z99_1746560
root=$base/lcdm_g1059_l11_${SLURM_JOB_ID:?}
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g1059_ic.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 137438953472
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir g1059 200
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Diagnostic MUSIC z99 L8-11. No RAMSES dumps or backups. Planned 96 GiB. free_bytes=$free" > storage.txt
cat > parents.sha256 <<END
687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415  $src/MUSIC
481ee89d3cd919ed1cd1f68d1eec36db47cdb5154eb04bf67220e86d84c496fb  $src/g434/music.conf
fe6282a9c192146ce1dcea1fe8f682c5b1b325b0eacf27ceccc8e509242cb6b3  $src/200/transfer_z99.dat
29770383bde826f685e2c70c33b807cccc5cf1e7e9a3e5133320e86a9b2efc8f  $src/g434/wnoise_0008.bin
END
sha256sum -c --status parents.sha256
cp "$src/MUSIC" .
cp "$src/g434/music.conf" reference.conf
cp "$src/200/transfer_z99.dat" 200/
for name in g1059_ic rar_dwarf_margin lcdm_g434_enclosing lcdm_g434_trace_density;do
  git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
get_result(){ git -C "$repo" show "$rev:provenance/results/$1" > "$2"; }
get_result lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py audit_trace_coverage.py
get_result qumond_gr_transfer_sampling_1272228/verify_parent_noise.py verify_parent_noise.py
get_result ddo47_buffer_1756732/products/region_4_8.ini region.ini
get_result ddo47_buffer_1756732/products/points_4.txt points.txt
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -B g1059_ic.py prepare 11
sha256sum MUSIC *.py region.ini points.txt g1059/music.conf 200/transfer_z99.dat > inputs.sha256
(cd g1059 && srun --mpi=pmi2 --cpu-bind=cores "$root/MUSIC" music.conf > "$root/music.log" 2>&1)
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log; then touch FAILED; exit 1; fi
env -u LD_LIBRARY_PATH "$py" -B g1059_ic.py "$src/g434/wnoise_0008.bin" 11
sha256sum -c --status parents.sha256 inputs.sha256
sha256sum inputs.sha256 parents.sha256 revision.txt job.sbatch storage.txt music.log audit.json ics/level_*/ic_* g1059/wnoise_*.bin > artifacts.sha256
echo GEOMETRY_CHECKED_ONLY > COMPLETE
