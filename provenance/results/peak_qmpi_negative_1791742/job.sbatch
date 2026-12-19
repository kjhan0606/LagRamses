#!/bin/bash
#SBATCH --job-name=rar-qmpi-neg
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_negative_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qmpi_negative_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qmpi_negative.sbatch")
root=$base/runs/peak_qmpi_negative_$SLURM_JOB_ID
cd "$root"
grep -Fxq "$SLURM_JOB_ID $rev" AUDITED
test "$SLURM_NTASKS" = 4
mkdir claimed
trap 'echo "Failure on line $LINENO" >"$root/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum --strict --status -c staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
echo "HDF5 reader rejection. $root/{standard_reader,trial_reader}/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps and backups. Free bytes $free." >policy.txt
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
dt=0.0025
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=$dt
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
export RAR_QUMOND_SEQUENTIAL_SEED=1
ln -s "$base/runs/peak_pop_fresh_1791712"/{ic3,ic4,ic5,ssp} .
export RAR_HDF5_PRESERVE_HILBERT=1
export I_MPI_DEBUG=0 FORT_BUFFERED=FALSE
for mode in standard_reader trial_reader;do
    if [[ "$mode" == standard_reader ]];then
        run=$base/runs/peak_qmpi_1791735
        build=$base/builds/peak_morton_1791685
        manifest=peak_energy_build_1791684/1791685_artifacts.sha256
        width=0.03125
        grep -Fxq QUMOND_MPI_POP_EVOLVED "$run/COMPLETE"
        grep -Fxq 2f7920e38ea9d518ecff32a51711233d7582da85 "$run/revision.txt"
    else
        run=$base/runs/peak_pop_restart_1791699
        build=$base/builds/peak_morton_1791726
        manifest=peak_qmpi_build_1791726/build.sha256
        width=0.015625
        cmp "$run/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_pop_restart_1791699/artifacts.sha256")
    fi
    (cd "$build";cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/$manifest")
        sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$run";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 initial.sha256)
    (
        cd "$mode"
        cp effective.nml "../$mode.nml"
        sed -e 's/^ foutput=.*/ foutput=1000000000/' "$run/resume.nml" |cmp - effective.nml
        mkdir output_00001
        cp "$run"/continuous/output_00001/{COMPLETE,data_00001.h5,info_00001.txt} output_00001/
        sha256sum output_00001/* "$build/source/bin/ramses_final3d" >inputs.sha256
        export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
        rc=0
        srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
            "$build/source/bin/ramses_final3d" effective.nml </dev/null >launcher.log 2>&1 || rc=$?
        test "$rc" -ne 0
        grep -F 'ERROR: stellar source restart identity mismatch or invalid source input' rank_0.log >"../$mode.txt"
        if grep -Eq 'STELLAR_SOURCE_RESTART_IDENTITY_PASS|Starting time integration|Run completed' rank_*.log;then exit 1;fi
        shopt -s nullglob
        outs=(output_*) backups=(backup_*)
        test "${#outs[@]}" = 1 && test "${#backups[@]}" = 0 || exit 1
        sha256sum --strict --status -c inputs.sha256
    )
done
sha256sum */rank_*.log */launcher.log */inputs.sha256 >logs.sha256
sha256sum --strict --status -c staged.sha256
sha256sum job.sbatch *.nml revision.txt AUDITED staged.sha256 policy.txt logs.sha256 standard_reader.txt trial_reader.txt >artifacts.sha256
echo QUMOND_MPI_POP_MISMATCH_REJECTED >COMPLETE
