#!/bin/bash
#SBATCH --job-name=rar-g480-l11
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions
rev=${1:?Full revision}
last=${2:?Level}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_ic.sbatch")
case "$last" in
  11) budget=16; mem=65536 ;;
  12) budget=80; mem=393216 ;;
  *) exit 2 ;;
esac
test "$SLURM_MEM_PER_NODE" -ge "$mem"
free=$(df -B1 --output=avail "$ic" | tail -1)
test "$free" -ge "$((2*budget*1024**3))"
root=$ic/dmo_g480_l${last}_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir work comparison
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Group 480 DMO IC z49 L8-$last only. No snapshots or backups. budget_GiB=$budget free_bytes=$free config=$root/work/music.conf" > storage.txt
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
py=/home/kjhan/miniconda3/bin/python
map=$base/analysis/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy
eight=$ic/dmo_parent_z49_n256_1269226/work/wnoise_0008.bin
nine=$ic/dmo_parent_z49_n512_1754998/work/wnoise_0009.bin
music=/home/kjhan/BackUP/rar/build/lagmusic_qumond_cpu_20261103/MUSIC
ldd "$music" > libraries.txt
if grep -F 'not found' libraries.txt; then touch FAILED; exit 1; fi
cat > parents.sha256 <<END
687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415  $music
c0de6ba260c2d693eaa60d765d6a285a8db9883669ac41afe8287c386ab77ae4  $map
a15a81df64e8095399851cc8ce48a0c20434534da920d51f23416e13128c7bbf  $eight
635f282b3d1629c892b89df710dec73353b35689c66b4453a61214586fd08d94  $nine
END
sha256sum -c --status parents.sha256
paired=()
if [[ "$last" == 12 ]]; then
  low=$ic/dmo_g480_l11_1758457
  phase=$base/analysis/g480_phase_1758481
  grep -Fxq G480_DMO_IC_VERIFIED "$low/COMPLETE"
  grep -Fxq G480_PHASE_ONLY "$phase/COMPLETE"
  (cd "$low"; sha256sum -c --status inputs.sha256 artifacts.sha256)
  (cd "$phase"; sha256sum -c --status artifacts.sha256 parents.sha256)
  sha256sum "$low"/{inputs,artifacts}.sha256 "$phase"/artifacts.sha256 >> parents.sha256
  paired=(pair.json)
fi
ref=provenance/results
tools=provenance/tools
git -C "$repo" archive "$rev" "$tools" "$ref/ngc1744_regions_1758353" "$ref/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat" "$ref/lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py" "$ref/qumond_gr_transfer_sampling_1272228/verify_parent_noise.py" | tar -xf -
(cd "$ref/ngc1744_regions_1758353"; sha256sum -c --status artifacts.sha256)
cp "$ref/lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py" "$ref/qumond_gr_transfer_sampling_1272228/verify_parent_noise.py" "$tools/"
run_check(){ env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_ic.py" "$last" "$1" "$map" "$eight" "$nine"; }
run_check prepare
if [[ "$last" == 12 ]]; then cmp points.txt "$low/points.txt"; fi
cat storage.txt forecast.json
sha256sum forecast.json points.txt work/music.conf region.ini comparison/inputs.json "$ref/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat" > inputs.sha256
(cd work; srun --mpi=pmi2 --cpu-bind=cores "$music" music.conf > ../music.log 2>&1)
grep -Fq 'Done!' music.log
grep -Fq 'Generating velocity perturbations' work/music.conf_log.txt
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log; then touch FAILED; exit 1; fi
run_check verify
if [[ "$last" == 12 ]]; then
  env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_pair.py" "$low" "$root" pair.json
fi
sha256sum -c --status parents.sha256 inputs.sha256
sha256sum parents.sha256 inputs.sha256 storage.txt libraries.txt revision.txt job.sbatch music.log work/music.conf_log.txt audit.json "${paired[@]}" work/wnoise_*.bin ics/level_*/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G480_DMO_IC_VERIFIED > COMPLETE
