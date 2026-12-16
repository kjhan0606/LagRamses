#!/bin/bash
#SBATCH --job-name=rar-g480-h12
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_h12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_h12_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
build=/home/kjhan/BackUP/rar/build/rar_ic_density_detail_cf884fa
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_h12.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
root=$base/runs/g480_h12_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
module purge
ref=provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923
tools=provenance/tools
git -C "$repo" archive "$rev" "$tools"/{g480_h12,g480_hread,lcdm_g434_trace_density,lcdm_g434_density_floor_summary,lcdm_compare_start_density_floors}.py "$ref"/{run.log.gz,effective.nml,density_floor_summary.json,solver_revision.txt,inputs.sha256} provenance/results/{g480_read12_1758889/reader.json,g480_hread_1762979/reader.json,g480_fluid12_1763074/work/music.conf} | tar -xf -
(cd "$build"; grep -Fxq BUILD_SUCCESS COMPLETE; sha256sum -c --status PAYLOAD.sha256)
grep -Fxq "commit $(cat "$ref/solver_revision.txt")" "$build/source.txt"
cp "$build/ramses_final3d" .
grep '  ramses_final3d$' "$ref/inputs.sha256" | sha256sum -c --status
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONOPTIMIZE=0
py=/home/kjhan/miniconda3/bin/python
prior=$base/runs/g480_hread_1762979
low=$base/initial_conditions/g480_reaudit_1762967
cmp "$prior/reader.json" provenance/results/g480_hread_1762979/reader.json
(cd "$prior"; sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
(cd "$low"; sha256sum -c --status inputs.sha256 artifacts.sha256)
sha256sum "$prior"/artifacts.sha256 "$low"/artifacts.sha256 "$build/PAYLOAD.sha256" > parents.sha256
env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_h12.py" prepare "$low" "$prior"
echo "L12 z99 Group 480 fixed map reader. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. Zero dumps or backups, 0 bytes. free_bytes=$free $root/effective.nml" > storage.txt
cat storage.txt effective.nml
if [[ $2 == test ]]; then
    sha256sum job.sbatch revision.txt storage.txt effective.nml parents.sha256 regression.json > artifacts.sha256
    echo G480_H12_TEST > COMPLETE
    exit 0
fi
[[ $2 =~ ^[0-9]+$ ]]
test "$SLURM_NTASKS" = 8
test "$SLURM_MEM_PER_NODE" -ge 262144
testdir=$base/runs/g480_h12_$2
grep -Fxq G480_H12_TEST "$testdir/COMPLETE"
(cd "$testdir"; sha256sum -c --status artifacts.sha256)
cmp "$testdir/effective.nml" effective.nml
cmp "$testdir/regression.json" regression.json
cmp "$testdir/revision.txt" revision.txt
ic=$base/initial_conditions/g480_fluid12_1763079
grep -Fxq G480_FLUID_IC_AUDITED "$ic/COMPLETE"
cmp "$ic/work/music.conf" provenance/results/g480_fluid12_1763074/work/music.conf
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256 noise.sha256 parents.sha256)
sha256sum "$ic/artifacts.sha256" "$testdir/artifacts.sha256" >> parents.sha256
for i in 8 9 10 11 12; do ln -s "$ic/ics/level_$(printf '%03d' "$i")" "ic$i"; done
sha256sum job.sbatch revision.txt storage.txt effective.nml parents.sha256 ramses_final3d > inputs.sha256
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch FAILED; exit 1; fi
env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_h12.py" verify "$ic"
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 reader.json regression.json run.log > artifacts.sha256
echo G480_H12_ONLY > COMPLETE
