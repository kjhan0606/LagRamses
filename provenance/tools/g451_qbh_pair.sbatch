#!/bin/bash
#SBATCH --job-name=rar-g451-qbh-pair
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qbh_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qbh_pair_%j.err
# Run both original and repartitioned layouts from one native checkpoint.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_qbh_pair.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/g451_qbh_start_iAMkSz6a
reader=$base/builds/g451_live_reader_q_1898189
grep -Fxq G451_QBH_BASELINE "$src/COMPLETE"
grep -Fxq G451_LIVE_BUILT_q "$reader/COMPLETE"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_1793072/source/patch/lagRamses/amr_step.jaehyun.f90"
grep -Fq -- '-DRAR_POPIII_Q_MPI -DPHASE0_STELLAR_ENRICHMENT' "$reader/compile.txt"
cmp "$reader/source/patch/lagRamses/restore_hdf5.f90" <(git -C "$repo" show "$rev:patch/lagRamses/restore_hdf5.f90")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
verify(){
    sha256sum --strict --status -c parents.sha256
    (cd "$reader";sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
    (cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256 raw.sha256 parents.sha256)
}
arms=(reference doubled noflag sign history mass)
if [[ $2 == stage ]];then
    root=$(mktemp -d "$base/runs/g451_qbh_pair_XXXXXXXX")
    cd "$root"
    echo "$rev" >revision.txt
    show g451_qbh_pair.sbatch >job.sbatch
    for file in g451_repack g451_hilbert g451_live_header g451_stellar_ranks g451_qbh_pair;do
        show "$file.py" >"$file.py"
    done
    git -C "$repo" show "$rev:patch/cuRamses/hilbert.f90" >hilbert.f90
    show zoom_hydro_runtime.sh >runtime.sh
    cat >parents.sha256 <<EOF
9e42075cb6aad9fbc92a899befe1aaa242c29c28a1a4f8eb41c1b3f08ce9d288  $src/artifacts.sha256
1081b83d0729c5b46e87119554fefe6f86e7c4c094ae279386478eeefdb30b09  $src/continuous/output_00001/data_00001.h5
20592d9291c9dfa141cb983e72ee48cebcf1f022b183883904d6b1a57e996f93  $reader/artifacts.sha256
009ce82a0586dbbe586776214acb46cefda9a9194448cd2f00af7639a1d0f121  $reader/source/bin/ramses_final3d
EOF
    verify
    cp "$reader/source/bin/ramses_final3d" "$src/cooling.sh" .
    ln -s "$src"/{ssp,ic3,ic4,ic5} .
    ln -s "$src" baseline
    for arm in "${arms[@]}";do
        mkdir "$arm"
        input=denial
        if [[ $arm == reference || $arm == doubled ]];then input=reference;fi
        cp "$src/$input/effective.nml" "$arm/effective.nml"
        echo "$root/$arm/effective.nml" >>policy.txt
        for key in cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_fftw=.true. \
            abort_on_mg_nonconvergence=.true. cooling=.true. metal=.true. agn=.true. sink=.true. \
            rt=.false. dust_mass_enabled=.false. levelmin=3 levelmax=10 ngridtot=120000 \
            rar_composite_birth=.true. rar_birth_level=5 nstepmax=8 noutput=1 aout=1.1 \
            tout=1.0d100 fbackup=1000000000 nrestart=1;do
            grep -Fxq " $key" "$arm/effective.nml"
        done
    done
    echo "Two QUMOND controls from step 4 to 8 on 4 and 8 ranks, four expected refusals. noutput=1 aout=1.1 (dummy) tout=1e100 fbackup=1000000000. foutput=8 for both accepted runs and 1000000000 for the rest. Two outputs (~52 MiB each) and three isolated input copies. No backups. Free bytes=$free." >>policy.txt
    sha256sum job.sbatch revision.txt policy.txt *.sh *.py hilbert.f90 ramses_final3d ssp/* ic*/* parents.sha256 \
        {reference,doubled,noflag,sign,history,mass}/effective.nml >inputs.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$2
[[ $root == "$base"/runs/g451_qbh_pair_???????? ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
test "$SLURM_NTASKS" = 8
test "$SLURM_MEM_PER_CPU" = 2048
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
test baseline -ef "$src"
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256
verify
cat policy.txt
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
python_check(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g451_qbh_pair.py "$@"; }
python_check negatives >copies.json
out=$root
model=q
source runtime.sh
unset RAR_QUMOND_SECANT_GUESS
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
for arm in "${arms[@]}";do
  (
    cd "$root/$arm"
    n=8
    negative=''
    export RAR_HDF5_PRESERVE_HILBERT=0 RAR_HDF5_REPARTITION_STELLAR=1 RAR_HDF5_REPARTITION_QUMOND_SINK=1
    case $arm in
       reference)
           n=4
           export RAR_HDF5_PRESERVE_HILBERT=1
           unset RAR_HDF5_REPARTITION_STELLAR RAR_HDF5_REPARTITION_QUMOND_SINK
           markers=('saved Hilbert ownership') ;;
       doubled)
           markers=(RAR_QUMOND_SINK_REPARTITION_V1 RAR_LIVE_REPARTITION_V1 'Particle redistribution done.') ;;
       noflag)
           unset RAR_HDF5_REPARTITION_QUMOND_SINK
           negative='missing sink repartition opt-in' ;;
       sign) negative='invalid sink cloud index at MPI repartition' ;;
       history) negative='unsupported QUMOND sink history at repartition' ;;
       mass) negative='QUMOND cloud mass mismatch at repartition' ;;
    esac
    if [[ $arm == reference || $arm == doubled || $arm == noflag ]];then ln -s "$src/continuous/output_00001" .;fi
    test -f output_00001/COMPLETE
    if [[ -n $negative ]];then cmp effective.nml "$src/denial/effective.nml";else cmp effective.nml "$src/reference/effective.nml";fi
    env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
    test ! -e output_00002
    rc=0
    srun --ntasks="$n" --cpus-per-task=1 --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores \
        --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
        ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1 || rc=$?
    echo "$rc" >exit.txt
    shopt -s nullglob
    dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
    test "${#backups[@]}" = 0
    test "${#logs[@]}" = "$n"
    if [[ -n $negative ]];then
        test "${dumps[*]}" = output_00001
        grep -Fq RAR_QUMOND_REPARTITION_V1 rank_0.log
        grep -Fq "$negative" rank_*.log
        if grep -Eq 'Run completed|RAR_QUMOND_EVOLVE_END_V1|RAR_LIVE_REPARTITION_V1' rank_*.log;then exit 1;fi
        exit 0
    fi
    test "$rc" = 0
    bash ../cooling.sh . "$n"
    for marker in 'Run completed' STELLAR_SOURCE_RESTART_IDENTITY_PASS 'AGN checkpoint ledger restored: sinks=2' \
        RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_RESTART_CLOCK_V1 RAR_QUMOND_EVOLVE_END_V1 "${markers[@]}";do
        grep -Fq "$marker" rank_0.log
    done
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
    test "${dumps[*]}" = 'output_00001 output_00002'
    grep -Fxq 00002 output_00002/COMPLETE
    test -s output_00002/data_00002.h5
  )
done
sha256sum {reference,doubled}/output_00002/* {sign,history,mass}/output_00001/* >raw.sha256
sha256sum {reference,doubled,noflag,sign,history,mass}/*.log >logs.sha256
verify
grep -HE 'saved Hilbert ownership|RAR_.*REPARTITION_V1|STELLAR_SOURCE_RESTART_IDENTITY_PASS|AGN checkpoint ledger restored|ERROR:|Run completed' \
    {reference,doubled,noflag,sign,history,mass}/rank_*.log |sed 's/[[:space:]]*$//' >markers.txt
python_check compare >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256 raw.sha256
sha256sum job.sbatch revision.txt policy.txt claimed/jobid *.sh *.py copies.json comparison.json \
    {reference,doubled,noflag,sign,history,mass}/{exit.txt,runtime.txt,effective.nml} \
    markers.txt inputs.sha256 parents.sha256 logs.sha256 raw.sha256 >artifacts.sha256
echo G451_QBH_PAIRED >COMPLETE
