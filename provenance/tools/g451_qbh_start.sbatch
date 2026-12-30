#!/bin/bash
#SBATCH --job-name=rar-g451-qbh-start
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qbh_start_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qbh_start_%j.err
# A new checkpoint with the G451 stellar schema. The earlier sequential seed
# experiment supplies the ICs and seed parameters, never its HDF5 metadata.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_qbh_start.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/astra_sequential_seed_run_1781748
reader=$base/builds/g451_live_reader_q_1897441
peak=$base/runs/peak_qmpi_1791735
grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED "$src/COMPLETE"
grep -Fxq G451_LIVE_BUILT_q "$reader/COMPLETE"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_1793072/source/patch/lagRamses/amr_step.jaehyun.f90"
grep -Fq -- '-DRAR_POPIII_Q_MPI -DPHASE0_STELLAR_ENRICHMENT' "$reader/compile.txt"
diff -qr "$src/ssp" "$peak/ssp"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
if [[ $2 == stage ]];then
    root=$(mktemp -d "$base/runs/g451_qbh_start_XXXXXXXX")
    cd "$root"
    echo "$rev" >revision.txt
    show g451_qbh_start.sbatch >job.sbatch
    show zoom_hydro_runtime.sh >runtime.sh
    cat >parents.sha256 <<EOF
b7ef1e36e660e5fc6a99adcb67e1c21923376cffb4656257417d87a8104d0ece  $src/inputs.sha256
cad7b5686d67b0c571abf996dc3115482bec1faa50806856549f921c5e717509  $src/continuous/effective.nml
a775178bd98216cc34aff755563c181eec6718f8d174a018a5dbde8a642ae575  $src/resume/effective.nml
c0f869620e58b9ebd820c958a200ad641dc90a2da2e9d9bb345efab98840fec7  $reader/artifacts.sha256
628d27bca41b7cf28cd4aaaad56a09f650fa24ca66378e81f85e143b351c89b7  $reader/source/bin/ramses_final3d
38d1344066a0603f1925f2b35fd765588838de701f782f09626c875fe9ab4369  $peak/cooling.sh
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$reader";sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
    (cd "$src";sha256sum --strict --status -c inputs.sha256)
    cp "$reader/source/bin/ramses_final3d" "$peak/cooling.sh" .
    ln -s "$src"/{ssp,ic3,ic4,ic5} .
    mkdir continuous reference denial
    for arm in continuous reference denial;do
        input=resume
        if [[ $arm == continuous ]];then input=continuous;fi
        sed -e '/^ rar_composite_birth=.true.$/a\ rar_early_gas_refine=.true.' \
            -e 's/^ ngridtot=15000$/ ngridtot=120000/' "$src/$input/effective.nml" >"$arm/effective.nml"
        if [[ $arm == denial ]];then
            sed -i 's/^ foutput=8$/ foutput=1000000000/' "$arm/effective.nml"
        fi
        echo "$root/$arm/effective.nml" >>policy.txt
        for key in cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_fftw=.true. \
            abort_on_mg_nonconvergence=.true. cooling=.true. metal=.true. agn=.true. sink=.true. \
            rt=.false. dust_mass_enabled=.false. levelmin=3 levelmax=10 ngridtot=120000 \
            rar_early_gas_refine=.true. rar_birth_level=5 nstepmax=8 noutput=1 aout=1.1 \
            tout=1.0d100 fbackup=1000000000;do
            grep -Fxq " $key" "$arm/effective.nml"
        done
    done
    for spec in continuous:4 reference:8 denial:1000000000;do
        grep -Fxq " foutput=${spec#*:}" "${spec%:*}/effective.nml"
    done
    echo "Small QUMOND seed control. 4-rank steps 0-8, 4-rank replay 4-8, 8-rank expected refusal. noutput=1 aout=1.1 (dummy) tout=1e100 fbackup=1000000000. foutput=4,8,1000000000. Three outputs (~52 MiB each, 156 MiB total), no backups. Free bytes=$free." >>policy.txt
    sha256sum job.sbatch revision.txt policy.txt *.sh ramses_final3d ssp/* ic*/* parents.sha256 \
        {continuous,reference,denial}/effective.nml >inputs.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$2
[[ $root == "$base"/runs/g451_qbh_start_???????? ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
test "$SLURM_NTASKS" = 8
test "$SLURM_MEM_PER_CPU" = 2048
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$reader";sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
cat policy.txt
out=$root
model=q
source runtime.sh
unset RAR_QUMOND_SECANT_GUESS
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
for arm in continuous reference denial;do
  (
    cd "$root/$arm"
    n=4
    if [[ $arm != continuous ]];then
        ln -s ../continuous/output_00001 .
        export RAR_HDF5_PRESERVE_HILBERT=1
    fi
    if [[ $arm == denial ]];then
        export RAR_HDF5_PRESERVE_HILBERT=0 RAR_HDF5_REPARTITION_STELLAR=1
        n=8
    fi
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
    if [[ $arm == denial ]];then
        test "${dumps[*]}" = output_00001
        grep -Fq RAR_QUMOND_REPARTITION_V1 rank_0.log
        grep -Fq 'QUMOND repartition supports only stellar particles' rank_*.log
        if grep -Eq 'Run completed|RAR_QUMOND_EVOLVE_END_V1' rank_*.log;then exit 1;fi
        exit 0
    fi
    test "$rc" = 0
    bash ../cooling.sh . "$n"
    for marker in 'Run completed' RAR_QUMOND_FFT_PRECOND_V1 RAR_EARLY_GAS_REFINE RAR_QUMOND_EVOLVE_END_V1;do
        grep -Fq "$marker" rank_0.log
    done
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
    test "${dumps[*]}" = 'output_00001 output_00002'
    for i in 1 2;do
        grep -Fxq "0000$i" "output_0000$i/COMPLETE"
        test -s "output_0000$i/data_0000$i.h5"
    done
    if [[ $arm == continuous ]];then
        grep -Fq RAR_SEQUENTIAL_SEED_V1 rank_0.log
    else
        grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log
        grep -Fq 'AGN checkpoint ledger restored: sinks=' rank_0.log
    fi
  )
done
sha256sum continuous/output_00001/* {continuous,reference}/output_00002/* >raw.sha256
sha256sum {continuous,reference,denial}/*.log >logs.sha256
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256 raw.sha256
grep -hE 'RAR_SEQUENTIAL_SEED_V1|saved Hilbert ownership|RAR_.*REPARTITION_V1|STELLAR_SOURCE_RESTART_IDENTITY_PASS|AGN checkpoint ledger restored|QUMOND repartition supports only|Run completed' {continuous,reference,denial}/rank_*.log |sed 's/[[:space:]]*$//' >markers.txt
sha256sum job.sbatch revision.txt policy.txt claimed/jobid *.sh {continuous,reference,denial}/{exit.txt,runtime.txt,effective.nml} \
    markers.txt inputs.sha256 parents.sha256 logs.sha256 raw.sha256 >artifacts.sha256
echo G451_QBH_BASELINE >COMPLETE
