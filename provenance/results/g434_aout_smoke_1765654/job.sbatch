#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/rar_hilbert_restore_1765604
audit=$base/analysis/g434_active_cap_post_1765612
out=$base/runs/g434_aout_smoke_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
(cd "$audit"; grep -Fxq G434_ACTIVE_CAP_RESTART_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
for name in ic3 ic4 ic5 ssp ramses_final3d; do ln -s "$parent/$name" "$name"; done
ln -s "$parent/continuous/output_00001" output_00001
python=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
target=$("$python" -B -c 'import h5py; f=h5py.File("output_00001/data_00001.h5"); print(format(f["header"].attrs["aexp"].item()+1e-7, ".17g"))')
sed -e "s/^ aout=1[.]1$/ aout=$target/" -e 's/^ foutput=8$/ foutput=1000000000/' "$parent/resume/effective.nml" > effective.nml
sed -i -e "s|../ssp/|ssp/|g" -e "s|../ic|ic|g" effective.nml
grep -Fxq " aout=$target" effective.nml
grep -Fxq ' noutput=1' effective.nml
grep -Fxq ' tout=1.0d100' effective.nml
grep -Fxq ' foutput=1000000000' effective.nml
grep -Fxq ' fbackup=1000000000' effective.nml
printf 'One target snapshot of at most 64 MiB, no backups. Available bytes %s.\n' "$(df -B1 --output=avail "$base" | tail -1)"
cat effective.nml | awk '/^ (noutput|aout|tout|foutput|fbackup|nstepmax|levelmax)=/'
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r flag; do unset "$flag"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_COOLING_FRW_INTEGRAL=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
srun --mpi=pmi2 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' ./ramses_final3d effective.nml
grep -Fq 'Run completed' rank_0.log
test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 rank_0.log)" -eq 1
test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f')" = output_00002
test -e output_00002/COMPLETE
test -z "$(find . -maxdepth 1 -name 'backup_*' -print -quit)"
test "$(stat -c %s output_00002/data_00002.h5)" -le 67108864
env -u LD_LIBRARY_PATH "$python" -B - "$target" <<'PY' > endpoint.json
import json
import sys
import h5py
with (
    h5py.File("output_00001/data_00001.h5") as initial,
    h5py.File("output_00002/data_00002.h5") as final,
):
    a0, a1 = [h["header"].attrs["aexp"].item() for h in (initial, final)]
    n0, n1 = [h["header"].attrs["nstep_coarse"].item() for h in (initial, final)]
    target = float(sys.argv[1])
    assert a0 < target <= a1 and n1 == n0 + 1
    print(json.dumps(dict(target=target, start_aexp=a0, end_aexp=a1, start_step=n0, final_step=n1), indent=2))
PY
sha256sum effective.nml endpoint.json rank_*.log output_00002/data_00002.h5 > artifacts.sha256
printf 'G434_QUMOND_AOUT_FIRST_CROSSING_VERIFIED\n' > COMPLETE
