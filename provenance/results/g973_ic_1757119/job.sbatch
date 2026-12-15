#!/bin/bash
#SBATCH --job-name=rar-g973-l12
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
export PYTHONOPTIMIZE=0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
src=$base/lcdm_g434_enclosing_z99_1746560
root=$base/lcdm_g973_l12_${SLURM_JOB_ID:?}
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g973_ic.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 34359738368
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir g973 200
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Diagnostic MUSIC z99 L8-12 G973. No RAMSES dumps or backups. Expected 7.05 GiB, budget 16 GiB. free_bytes=$free" > storage.txt
noise9=$base/dmo_parent_z49_n512_1754998/work/wnoise_0009.bin
cat > parents.sha256 <<END
635f282b3d1629c892b89df710dec73353b35689c66b4453a61214586fd08d94  $noise9
687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415  $src/MUSIC
481ee89d3cd919ed1cd1f68d1eec36db47cdb5154eb04bf67220e86d84c496fb  $src/g434/music.conf
fe6282a9c192146ce1dcea1fe8f682c5b1b325b0eacf27ceccc8e509242cb6b3  $src/200/transfer_z99.dat
29770383bde826f685e2c70c33b807cccc5cf1e7e9a3e5133320e86a9b2efc8f  $src/g434/wnoise_0008.bin
END
sha256sum -c --status parents.sha256
cp "$src/MUSIC" .
cp "$src/g434/music.conf" reference.conf
cp "$src/200/transfer_z99.dat" 200/
for name in g973_ic g1059_ic rar_dwarf_rank lcdm_g434_mode_pairs lcdm_g434_convergence rar_dwarf_margin lcdm_g434_enclosing lcdm_g434_trace_density;do
  git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
get_result(){ git -C "$repo" show "$rev:provenance/results/$1" > "$2"; }
get_result lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py audit_trace_coverage.py
get_result qumond_gr_transfer_sampling_1272228/verify_parent_noise.py verify_parent_noise.py
get_result dwarf_zoom_regions_1757092/products/regions.json regions.json
get_result dwarf_zoom_regions_1757092/products/sizing.csv sizing.csv
get_result dwarf_trace_all_1756982/products/traces.npz traces.npz
sha256sum -c --status <<END
36bc05af1aa393bfaef513ae81d59e271472cf397427f6cf8ed033b27d4a8d16  regions.json
e7704ab4079b86bc1decb16d5e91211beddfeb37ac9b89d70b01aafedd6f60f9  sizing.csv
4b5d63b8f55a3b89546ae8dc24f3b70e51ab69e142bcbfa6e008759e2dc8ce70  traces.npz
END
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -B g973_ic.py prepare
sha256sum MUSIC *.py traces.npz regions.json sizing.csv reference.conf region.ini points.txt g973/music.conf 200/transfer_z99.dat > inputs.sha256
(cd g973 && srun --mpi=pmi2 --cpu-bind=cores "$root/MUSIC" music.conf > "$root/music.log" 2>&1)
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log; then touch FAILED; exit 1; fi
env -u LD_LIBRARY_PATH "$py" -B g973_ic.py "$src/g434/wnoise_0008.bin" "$noise9"
sha256sum -c --status parents.sha256 inputs.sha256
sha256sum inputs.sha256 parents.sha256 revision.txt job.sbatch storage.txt music.log audit.json gas_and_phase.json density_velocity.json g973/{music.conf_log.txt,input_powerspec.txt} ics/level_*/ic_* g973/wnoise_*.bin > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_G973_INITIAL_CONDITIONS_ONLY > COMPLETE
