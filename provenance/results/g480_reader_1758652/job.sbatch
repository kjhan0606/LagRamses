#!/bin/bash
#SBATCH --job-name=rar-g480-read11
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/dmo_g480_l11_1758457
build_job=${2:?Grammar reader build ID}
[[ "$build_job" =~ ^[0-9]+$ ]]
build=$base/builds/g480_reader_$build_job
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_reader.sbatch")
test "$SLURM_NTASKS" = 8
test ! -e "$ic/FAILED" && test ! -e "$build/FAILED" || exit 2
grep -Fxq G480_READER_BUILD_ONLY "$build/COMPLETE"
grep -Fxq G480_DMO_IC_VERIFIED "$ic/COMPLETE"
extra=()
mode=()
if [[ "${3:-}" == --adaptive ]]; then
  test "$build_job" = 1758572
  mode=(--adaptive)
  extra=(mesh.json)
fi
if grep -Fxq fixed=1 "$build/revisions.txt"; then
  grep -Fxq 'runner=c137773465283f4f970e6ca27307f14bb385ca94' "$build/revisions.txt"
  cmp "$build/fixed.patch" <(git -C "$repo" show "$rev:provenance/tools/g434_fixed_map.patch")
  refbuild=$base/builds/g480_reader_1758572
  cmp "$build/build_options.txt" "$refbuild/build_options.txt"
  cmp "$build/source/patch/lagRamses/init_part.f90" "$refbuild/source/patch/lagRamses/init_part.f90"
  extra=(mesh.json)
else
  grep -Fxq 'runner=e9f675300131aeae0563d4e6c250969c1e33c7d8' "$build/revisions.txt"
fi
grep -Fxq 'source=9caad93707e30ecb12ce3e29449a0a46832f3b20' "$build/revisions.txt"
grep -Fxq 48276dacd9802f940cf23820d8374e88439b2c6f "$ic/revision.txt"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 8589934592
root=$base/runs/g480_l11_reader_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
echo "build=$build_job" >> revision.txt
cp "$0" job.sbatch
(cd "$build"; sha256sum -c --status artifacts.sha256)
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$build/source/patch/lagRamses/amr_step.jaehyun.f90"
sha256sum "$build/artifacts.sha256" "$ic/inputs.sha256" "$ic/artifacts.sha256" > parents.sha256
cp "$build/ramses_final3d" .
cmp "$build/ramses_final3d" ramses_final3d
tools=provenance/tools
git -C "$repo" archive "$rev" "$tools" | tar -xf -
cp "$tools/g480_l11.nml" effective.nml
for i in 8 9 10 11; do ln -s "$ic/ics/level_$(printf '%03d' "$i")" "ic$i"; done
printf 'Group 480 L11 z49 DMO reader only. nstepmax=0 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. Zero dumps and backups, expected 0 bytes. free_bytes=%s\n%s/effective.nml\n' "$free" "$root" > storage.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
if ((${#extra[@]})); then
  ref=provenance/results/g480_reader_1758575
  git -C "$repo" archive "$rev" "$ref" | tar -xf -
  cmp effective.nml "$ref/effective.nml"
fi
if ((${#mode[@]})); then env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_mesh.py" --prepare; fi
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_reader.py" prepare "$ic" "${mode[@]}"
if ((${#extra[@]})); then cmp target.xyz "$ref/target.xyz"; fi
cat storage.txt effective.nml
sha256sum target.xyz ramses_final3d effective.nml revision.txt job.sbatch parents.sha256 storage.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/dev-utilities/2025.3.0 intel/mpi/2021.17 gnu13/13.2.0
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_AMR_MAP_DIAGNOSTICS=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_reader.py" analyze "${mode[@]}"
if ((${#extra[@]})); then env -u LD_LIBRARY_PATH "$py" -EB "$tools/g480_mesh.py" "${mode[@]}"; fi
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 run.log reader.json "${extra[@]}" > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G480_L11_READER_ONLY > COMPLETE
