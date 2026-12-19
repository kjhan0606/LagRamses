#!/bin/bash
#SBATCH --job-name=rar-qpp-l-restart
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?pinned revision}
build=$base/builds/peak_morton_1791622
build_rev=f80d9e188551f839d92e4a7cdb507d4614c0bc45
manifest=peak_qpp_pop_1791622/1791622_artifacts.sha256
modes=(continuous split)
case ${2:-original} in
    original) ;;
    repair)
        build=$base/builds/peak_morton_1791684
        build_rev=7089b7ce7b2c34a79a75c72d45deb4ad13def8a9
        manifest=peak_energy_build_1791684/1791684_artifacts.sha256
        prior=$base/runs/peak_qpp_restart_1791636
        modes=(split) ;;
    *) exit 2 ;;
esac
parent=$base/runs/peak_qpp_early_l_1790530
root=$base/runs/peak_qpp_restart_$SLURM_JOB_ID
cd "$root"
test "$SLURM_NTASKS" = 8
grep -Fxq "$SLURM_JOB_ID $rev" AUDITED
mkdir claimed
trap 'echo "Failure on line $LINENO" >"$root/FAILED"' ERR
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_restart.sbatch")
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_qpp_restart.sh" >deck.sh
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" >cooling.sh
git -C "$repo" show "$rev:provenance/tools/peak_qpp_restart.py" >audit.py
sha256sum --strict --status -c staged.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((160*1024**3))
(cd "$parent"
 grep -Fxq 'QPP_EARLY_VERIFIED l' COMPLETE
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qpp_early_l_1790530/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
(cd "$build"
 grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 grep -Fxq "$build_rev" revision.txt
 grep -Fxq RAR_POPIII=1 build_options.txt
 grep -F ' -o stellar_ramses_runtime.o' commands.txt | grep -Fq -- '-DRAR_POPIII'
 grep -Fq -- '-DNVAR=18 ' commands.txt
 grep -Fxq 'PHASE0_STELLAR_ENRICHMENT=1' build_options.txt
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/$manifest")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$build/source/bin/ramses_final3d" .
cp "$parent/summary.json" parent.json
ln -s "$parent/ssp" .
for mode in "${modes[@]}";do
    cmp "$mode/effective.nml" <(bash deck.sh "$mode" <"$parent/effective.nml")
    cp "$mode/effective.nml" "$mode.nml"
    for f in ic{8..14} ssp;do ln -s "$parent/$f" "$mode/$f";done
done
if [[ -n ${prior:-} && ${2:-original} == repair ]];then
    git -C "$repo" show "$rev:provenance/tools/peak_energy_check.py" >energy.py
    (cd "$prior"
     grep -Fxq QPP_LCDM_RESTART_EVOLVED COMPLETE
     cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qpp_restart_1791636/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256 full.sha256)
    cmp split.nml "$prior/split.nml"
    echo "LCDM restart $root/split/effective.nml noutput=1 aout=0.010084 tout=1e100 foutput=fbackup=1e9 nstepmax=11. One dump at 16-22 GiB. No backup. Budget 30 GiB. Available $free bytes." >policy.txt
    sha256sum "$prior"/{artifacts.sha256,full.sha256} >prior.sha256
else
printf '%s\n' "LCDM q_PP restart with eight ranks, $root/{continuous,split}/effective.nml" \
    "continuous noutput=2 aout=0.010080,0.010084 split noutput=1 aout=0.010084" \
    "tout=1e100 foutput=fbackup=1e9 nstepmax=11, 3 dumps at 16-22 GiB each. No backup. Budget 80 GiB, available $free bytes." >policy.txt
fi
sha256sum revision.txt job.sbatch *.sh *.py *.nml policy.txt parent.json AUDITED staged.sha256 ramses_final3d \
    "$parent"/{full.sha256,artifacts.sha256} "$build/artifacts.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE PYTHONPATH
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_COOLING_LEVEL_SUMMARY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
export RAR_HDF5_PRESERVE_HILBERT=1
TIMEFORMAT='elapsed_seconds=%R'
for mode in "${modes[@]}";do
    if [[ $mode == continuous ]];then
        num=00001; src=$parent
    elif [[ ${2:-original} == repair ]];then
        num=00002; src=$prior/continuous
    else
        num=00002; src=$root/continuous
    fi
    (
    cd "$mode"
    mkdir "output_$num"
    for f in COMPLETE data_$num.h5 info_$num.txt;do
        test -s "$src/output_$num/$f"
        ln -s "$src/output_$num/$f" "output_$num/$f"
    done
    { time srun --kill-on-bad-exit=1 --mpi=pmi2 --cpu-bind=cores --distribution=block:block \
       --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null; } >launcher.log 2>timing.txt
    bash ../cooling.sh . 8
    grep -Fq 'Run completed' rank_0.log
    if grep -aiEq 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT|godunov\+sync lev=' rank_*.log;then exit 1;fi
    shopt -s nullglob
    outputs=(output_*) backups=(backup_*)
    test "${#backups[@]}" = 0
    test "${#outputs[@]}" = "$((4-10#$num))"
    test -L "output_$num/data_$num.h5"
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB ../audit.py "$mode" >summary.json
    )
    cp "$mode/summary.json" "$mode.json"
    cp "$mode/timing.txt" "$mode.txt"
    sha256sum "$mode"/rank_*.log "$mode"/launcher.log "$mode"/output_00003/{data_00003.h5,COMPLETE,info_00003.txt} >>full.sha256
    if [[ $mode == continuous ]];then
        sha256sum continuous/output_00002/{data_00002.h5,COMPLETE,info_00002.txt} >>full.sha256
    fi
done
sha256sum --strict --status -c inputs.sha256 staged.sha256 full.sha256
(cd "$parent";sha256sum --strict --status -c full.sha256)
extra=(continuous.txt)
marker=QPP_LCDM_RESTART_EVOLVED
if [[ ${2:-original} == repair ]];then
    sha256sum --strict --status -c prior.sha256
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB energy.py "$prior" >energy.json
    extra=(prior.sha256)
    marker=QPP_LCDM_ENERGY_CHECKED
fi
sha256sum job.sbatch revision.txt *.sh *.py *.nml policy.txt AUDITED staged.sha256 inputs.sha256 full.sha256 *.json "${extra[@]}" split.txt >artifacts.sha256
echo "$marker" >COMPLETE
