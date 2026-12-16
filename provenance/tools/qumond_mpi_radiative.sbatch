#!/bin/bash
#SBATCH --job-name=rar-q-mpi-heat
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_radiative_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_radiative_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=$1
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_mpi_radiative.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
out=$base/runs/qumond_mpi_radiative_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
evolution=$base/runs/qumond_mpi_evolution_1762766
audit=$base/analysis/qumond_mpi_evolution_replay_1762774
native=$base/analysis/qumond_native_partition_1762668
radiative=$base/runs/paired_wave_cooling_1762360_1
(cd "$audit"; grep -Fxq QUMOND_MPI_EVOLUTION_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256 parent.sha256)
(cd "$native"; grep -Fxq QUMOND_NATIVE_PARTITION_CHECKED COMPLETE; sha256sum --status -c artifacts.sha256 translated_ic.sha256)
(cd "$radiative"; grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE; sha256sum --status -c gate/artifacts.sha256)
sha256sum "$audit/artifacts.sha256" "$native/translated_ic.sha256" "$radiative/gate/artifacts.sha256" \
    "$evolution/ramses_final3d" > parents.sha256
cp "$evolution/ramses_final3d" .
cmp ramses_final3d "$evolution/ramses_final3d"
cp "$evolution/tests/"{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
for n in 1 4; do
    mkdir -p "ranks_$n/run"
    for l in 6 7; do ln -s "$native/ic$l" "ranks_$n/ic$l"; done
    path="$out/ranks_$n/run/effective.nml"
    cp "$radiative/gate/run/effective.nml" "$path"
    for field in 'nstepmax=2' 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'use_mond=.true.' \
        'use_fftw=.true.' 'gpu_fft=.false.' 'abort_on_mg_nonconvergence=.true.' \
        'sink=.false.' 't_star=0.' 'metal=.false.' 'dust_mass_enabled=.false.' 'rt=.false.' \
        'cooling=.true.' "cooling_method='original'" "riemann='hllc'" 'levelmin=6' 'levelmax=7' \
        'ic_refmap_fixed=.true.' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000'; do
        grep -Fxq " $field" "$path"
    done
    printf '%s ranks=%s\n' "$path" "$n" >> output_policy.txt
done
printf 'Two evolving gas steps on the native 64 cubed base mesh and one retained fine level. One unreachable a=1.1 (z=-0.09091) output, tout=1e100 and periodic intervals 1e9. Zero snapshots or backups. Binary and compact logs below 256 MiB. Available bytes %s.\n' "$free" >> output_policy.txt
cat output_policy.txt
sha256sum revision.txt job.sbatch parents.sha256 output_policy.txt *.py ramses_final3d ranks_*/run/effective.nml > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.02 RAR_GLOBAL_INVENTORY=1
for n in 1 4; do
    (cd "ranks_$n/run"; srun --mpi=pmi2 --ntasks="$n" --cpu-bind=cores ../../ramses_final3d effective.nml > run.log)
    grep -Fq 'Run completed' "ranks_$n/run/run.log"
    test -z "$(find "ranks_$n/run" -mindepth 1 -maxdepth 1 ! -name effective.nml ! -name run.log -print -quit)"
done
/home/kjhan/miniconda3/bin/python -B - <<'PY' > summary.json
import json
import re
from pathlib import Path

import numpy as np
from check_qumond_cosmo_step import records

both = []
for rank in (1, 4):
    log = (Path(f"ranks_{rank}/run/run.log")).read_text()
    if re.search(r"failed to converge|NaN/Inf detected|QUMOND .*failed|FATAL:", log, re.I):
        raise ValueError(f"invalid gravity or thermal step on {rank} ranks")
    field = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    end = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    if field.shape != (3, 10) or end.shape != (2, 5) or np.max(field[:, 5:7]) > 1e-9:
        raise ValueError(f"wrong solve count or residual on {rank} ranks")
    np.testing.assert_array_equal(field[:, 2], 290816)
    np.testing.assert_allclose(end[:, 1:3], np.column_stack((field[:2, 1], field[1:, 1])), atol=1e-13, rtol=0.)
    np.testing.assert_allclose(end[:, 4], end[0, 4], atol=0., rtol=1e-12)
    heat = records(re.sub(r"RAR_GLOBAL_INVENTORY_V2\s*after_cooling", "COOLED", log), "COOLED", 35)
    if len(heat) != 4:
        raise ValueError(f"expected cooling receipts on both levels and both epochs, saw {len(heat)}")
    both.append((field, end, heat))
one, four = both
np.testing.assert_allclose(one[1], four[1], atol=1e-12, rtol=0.)
np.testing.assert_allclose(one[2], four[2], atol=1e-12, rtol=2e-11)
force_error = np.max(abs(one[0][:, -1]/four[0][:, -1]-1.))
if force_error > 2e-8:
    raise ValueError(f"force RMS differs by {force_error}")
print(json.dumps(dict(steps=2, leaves=290816, max_relative_force_rms_difference=float(force_error),
                      max_relative_poisson_residual=float(max(np.max(a[0][:, 5:7]) for a in both)),
                      final_time=float(four[1][-1, 2])), indent=2))
PY
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum summary.json ranks_*/run/run.log > artifacts.sha256
echo DISTRIBUTED_RADIATIVE_EVOLUTION_VERIFIED > COMPLETE
