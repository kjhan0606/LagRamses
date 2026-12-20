#!/bin/bash
#SBATCH --job-name=rar-l-p3-reject
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3neg_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3neg_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$2
ref=/gpfs/kjhan/RAR_QUMOND/runs/peak_l_p3r_AddKbgNh
other=$base/builds/peak_morton_1791684
rev=$1
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_l_p3neg_[a-zA-Z0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_l_p3neg.sbatch")
(cd "$ref"
 grep -Fxq 1792182 jobid.txt
 grep -Fxq NATIVE_MPI_RESTART_MEASURED_ONLY COMPLETE
 grep -Fxq 42924ed11cc5442a7398a25e1b0e4808021239e2 revision.txt
 sha256sum --strict --status -c artifacts.sha256 logs.sha256 inputs.sha256)
(cd "$other"
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_energy_build_1791684/1791684_artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum --strict --status -c staged.sha256
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
ln -s "$ref"/{ic3,ic4,ssp} .
cp "$ref/ramses_final3d" experimental
cp "$other/source/bin/ramses_final3d" fresh_only
sha256sum experimental fresh_only revision.txt job.sbatch staged.sha256 "$ref"/{inputs.sha256,logs.sha256} >inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_SINK_POSITION_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
shopt -s nullglob
export FORT_BUFFERED=FALSE
for mode in marker model cut lowz legacy;do
    cd "$root/$mode"
    mkdir output_00001
    cp "$ref/continuous/output_00001/"{COMPLETE,data_00001.h5} output_00001/
    exe=experimental
    export RAR_STELLAR_LOWZ_TABLE_FLOOR=0
    reason='stellar source restart identity mismatch or invalid source input'
    case $mode in
        marker) echo 00002 > output_00001/COMPLETE; reason='missing or mismatched native primordial completion marker';;
        model) grep -Fxq ' eAGN_T=0.16' effective.nml;;
        cut) grep -Fxq ' rar_birth_cut=0.6' effective.nml;;
        lowz) export RAR_STELLAR_LOWZ_TABLE_FLOOR=1; reason='inadmissible low-Z diagnostic history';;
        legacy) exe=fresh_only;export RAR_HDF5_PRESERVE_HILBERT=1;;
    esac
    chmod 400 output_00001/{COMPLETE,data_00001.h5}
    sha256sum output_00001/* > checkpoint.sha256
    for k in nrestart=1 nstepmax=3 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000;do
        grep -Fxq " $k" effective.nml
    done
    rc=0
    srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
        "../$exe" effective.nml </dev/null >launcher.log 2>&1 || rc=$?
    sha256sum --strict --status -c checkpoint.sha256
    test "$rc" -ne 0
    if [[ $mode == lowz ]];then reason="Phase 0 startup preflight failed: +192|inadmissible low-Z diagnostic history";fi
    grep -Eh "$reason" rank_*.log > "$root/$mode.txt"
    if grep -Eq 'Run completed|Main step=|Fine step=|RAR_POPIII_V1|STELLAR_SOURCE_RESTART_IDENTITY_PASS' rank_*.log;then exit 1;fi
    outputs=(output_* backup_*)
    test "${#outputs[@]}" = 1
    printf '%s %s %s\n' "$mode" "$rc" "$reason" >> "$root/rejections.txt"
done
cd "$root"
sha256sum --strict --status -c staged.sha256 inputs.sha256
sha256sum */rank_*.log */launcher.log */checkpoint.sha256 >logs.sha256
for m in marker model cut lowz legacy;do cp "$m/effective.nml" "$m.nml";done
sha256sum job.sbatch *.nml revision.txt staged.sha256 inputs.sha256 logs.sha256 rejections.txt marker.txt model.txt cut.txt lowz.txt legacy.txt >artifacts.sha256
echo REJECTED_FIVE_INCOMPATIBLE_RESTARTS >COMPLETE
