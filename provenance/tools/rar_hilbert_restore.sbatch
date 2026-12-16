#!/bin/bash
#SBATCH --job-name=rar-hilbert-restore
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_hilbert_restore_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_hilbert_restore_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
model=${2:-newton}
[[ "$model" == newton || "$model" == qumond ]]
script=provenance/tools/rar_hilbert_restore.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$script")
donor=$base/builds/paired_fft_1760792
verified=$base/runs/qumond_mpi_stellar_1763434
fixture=$base/runs/qumond_cosmo_stellar_1751171
(cd "$donor"; grep -Fxq FFT_BUILD_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256)
(cd "$verified"; grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256 parents.sha256 inherited_objects.sha256)
(cd "$fixture"; grep -Fxq COSMO_STELLAR_TRANSACTIONS_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
out=$base/runs/rar_hilbert_restore_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
for level in 3 4 5; do ln -s "$fixture/ic$level" "ic$level"; done
ln -s "$fixture/ssp" ssp
mkdir continuous resume
sed -e '/^&stellar_enrichment_params$/,/^\/$/d' -e '/ nremap=0/a\ ordering="hilbert"' -e 's/ pic=.true./ pic=.false./' \
    -e 's/ use_mond=.true./ use_mond=.false./' -e 's/ cooling=.true./ cooling=.false./' \
    -e 's/ metal=.true./ metal=.false./' -e 's/ eps_star=0.3/ eps_star=0./' -e 's/ nstepmax=4/ nstepmax=5/' -e 's/ foutput=1000000000/ foutput=2/' \
    "$fixture/qumond_zero/effective.nml" > continuous/effective.nml
if [[ "$model" == qumond ]]; then
    sed -i 's/ use_mond=.false./ use_mond=.true./' continuous/effective.nml
fi
git -C "$repo" show "$revision:provenance/tools/qumond_g434_first_step.sbatch" \
    | sed -n '/^&STELLAR_ENRICHMENT_PARAMS$/,/^\/$/p' >> continuous/effective.nml
sed -e '/ outformat='\''hdf5'\''/a\ informat="hdf5"' -e 's/ nrestart=0/ nrestart=1/' -e 's/ foutput=2/ foutput=4/' \
    continuous/effective.nml > resume/effective.nml
printf '%s gas checkpoint verification with four CPU ranks. %s/{continuous,resume}/effective.nml. noutput=1 aout=1.1 tout=1e100 fbackup=1e9. foutput=2 writes at coarse steps 2 and 4. The resume run starts at step 2 and writes only at step 4. Three dumps, <=64 MiB each, up to 256 MiB total with logs and build. Available bytes %s.\n' "$model" "$out" "$free" > storage.txt
cat storage.txt
git -C "$repo" archive "$revision" patch/lagRamses/{backup_hdf5,restore_hdf5,amr_step.jaehyun,qumond_composite_runtime,poisson_commons}.f90 \
    patch/lagRamses/{amr_index.h,bimond_rational.f90} patch/cuRamses/adaptive_loop.jaehyun.f90 | tar xf -
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
while IFS= read -r flag; do unset "$flag"; done < <(compgen -e RAR_ || true)
python=/home/kjhan/miniconda3/bin/python
"$python" -B - "$donor" "$verified" <<'PY' > build.log 2>&1
import shlex
import subprocess
import sys
from pathlib import Path
donor, verified = map(Path, sys.argv[1:])
bin_dir = donor / "source/bin"
commands = [line for line in (donor / "make.log").read_text().splitlines() if line.startswith("mpiifx ")]
replaced = ("poisson_commons.o", "qumond_composite_runtime.o", "amr_step.jaehyun.o",
            "adaptive_loop.jaehyun.o", "backup_hdf5.o", "restore_hdf5.o")
for obj in replaced:
    command = shlex.split(next(line for line in commands if line.endswith(f" -o {obj}")))
    command[command.index("-I../patch/lagRamses")] = "-Ipatch/lagRamses"
    command[1:1] = [f"-I{verified}", f"-I{bin_dir}"]
    source = next(i for i, arg in enumerate(command) if arg.endswith(".f90"))
    name = Path(command[source]).name
    source_patch = "cuRamses" if obj == "adaptive_loop.jaehyun.o" else "lagRamses"
    command[source] = f"patch/{source_patch}/{name}"
    subprocess.run(command, check=True)
link = shlex.split(next(line for line in (verified / "build.log").read_text().splitlines()
                        if line.startswith("mpiifx ") and " -o ramses_final3d " in line))
for i, arg in enumerate(link):
    if arg.endswith(".o"):
        link[i] = Path(arg).name if Path(arg).name in replaced else str(verified / arg)
subprocess.run(link, check=True)
PY
if [[ "$model" == qumond ]]; then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01
fi
for mode in continuous resume; do
    (
        cd "$mode"
        if [[ "$mode" == resume ]]; then
            ln -s ../continuous/output_00001 output_00001
            export RAR_HDF5_PRESERVE_HILBERT=1
        fi
        srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:' run.log; then exit 1; fi
        test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
        test "$(find . -maxdepth 1 -type d -name 'output_*' | wc -l)" -eq "$([[ "$mode" == continuous ]] && echo 2 || echo 1)"
    )
done
grep -Fq 'HDF5: streaming restore with saved Hilbert ownership' resume/run.log
if [[ "$model" == qumond ]]; then
    grep -Fq RAR_QUMOND_RESTART_CLOCK_V1 resume/run.log
    test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 continuous/run.log)" -eq 5
    test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 resume/run.log)" -eq 3
fi
for path in continuous/output_0000{1,2} resume/output_00002; do
    test -f "$path/COMPLETE"
    test "$(stat -c %s "$path"/data_*.h5)" -le 67108864
done
env -u LD_LIBRARY_PATH "$python" -B - <<'PY' > summary.json
import json
import h5py
import numpy as np
with h5py.File("continuous/output_00001/data_00001.h5") as checkpoint, \
     h5py.File("continuous/output_00002/data_00002.h5") as uninterrupted, \
     h5py.File("resume/output_00002/data_00002.h5") as resumed:
    for field in ("bound_key", "bound_key_middle", "bound_key_low"):
        np.testing.assert_array_equal(checkpoint["domain"][field][:], resumed["domain"][field][:])
    for field in ("aexp", "time", "nstep_coarse"):
        np.testing.assert_allclose(uninterrupted["header"].attrs[field], resumed["header"].attrs[field], rtol=1e-12)
    errors = {}
    for level in uninterrupted["hydro"]:
        mesh_ref, mesh_res = (file["amr"][level] for file in (uninterrupted, resumed))
        np.testing.assert_array_equal(mesh_ref["ngrid_per_cpu"][:], mesh_res["ngrid_per_cpu"][:])
        order = [np.lexsort([mesh[f"xg_{i}"][:] for i in (3, 2, 1)]) for mesh in (mesh_ref, mesh_res)]
        for field in ("xg_1", "xg_2", "xg_3"):
            np.testing.assert_array_equal(mesh_ref[field][:][order[0]], mesh_res[field][:][order[1]])
        for field in uninterrupted["hydro"][level]:
            ref, res = [file["hydro"][level][field][:].reshape(-1, 8)[idx]
                        for file, idx in zip((uninterrupted, resumed), order)]
            errors[f"{level}/{field}"] = float(np.max(abs(ref-res)) / max(np.max(abs(ref)), 1e-30))
    if not errors or max(errors.values()) > 5e-8:
        raise ValueError(errors)
    print(json.dumps(dict(max_relative_hydro_difference=max(errors.values()), field_differences=errors), indent=2))
PY
test "$(du -sb "$out" | cut -f1)" -lt 268435456
sha256sum job.sbatch revision.txt summary.json storage.txt build.log */effective.nml */run.log \
    continuous/output_*/data_*.h5 resume/output_00002/data_00002.h5 > artifacts.sha256
echo HILBERT_STREAMING_CHECKPOINT_VERIFIED > COMPLETE
