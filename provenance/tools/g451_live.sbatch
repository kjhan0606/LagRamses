#!/bin/bash
#SBATCH --job-name=rar-g451-live
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_%j.err
# Read one unmodified stellar checkpoint twice with the same native reader.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
tolerance=${4:-original}
case $tolerance in
    original) ;;
    tight) test "$model" = l ;;
    *) exit 2 ;;
esac
deck(){
    if [[ $tolerance == tight ]];then
        grep -Fxq ' epsilon=1.0d-4' "$src/resume/effective.nml"
        sed 's/^ epsilon=1[.]0d-4$/ epsilon=1.0d-8/' "$src/resume/effective.nml"
    else
        cat "$src/resume/effective.nml"
    fi
}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_live.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case $model in
 q) src=$base/runs/peak_qmpi_1791735
    reader=$base/builds/g451_live_reader_q_1897441
    artifacts=c0f869620e58b9ebd820c958a200ad641dc90a2da2e9d9bb345efab98840fec7
    checkpoint=437b6a0481924db41b157cf7f87a60b2c6db4383ea86b2917b0744b9da88ba4d
    repartition=RAR_QUMOND_REPARTITION_V1
    prod=$base/runs/g451_extend_q_1804769
    build=1793072; ranks=8
    exe=628d27bca41b7cf28cd4aaaad56a09f650fa24ca66378e81f85e143b351c89b7
    nml=4758b1f8db2d80b49c4aeb3215b977f04331277fd8fb2978a865eb2de7943fb0
    schedule='Step 192 to 200. noutput=1 aout=1.1 (dummy) tout=1e100 foutput=200 fbackup=1000000000. One step-200 output per run, about 44502840 bytes.' ;;
 l) src=$base/runs/peak_l_p3r_AddKbgNh
    reader=$base/builds/g451_live_reader_l_1897471
    artifacts=96f60dc908550f0553208198c626593bcdf40530f198172392d57c1611f16219
    checkpoint=0525ae3d08493f4c1522d73470a5013429b5145909007f731d0763fa65e1c630
    repartition=RAR_LCDM_REPARTITION_V1
    prod=$base/runs/g451_extend_l_1804770
    build=1791971; ranks=16
    exe=96ec3089fe8640418a4833e77914f3137cdb9fa36be64aa2f3d9d6e2260d0892
    nml=2a1d37294dfb5d0812625d80008de713f6ccd3ca53253f91db7e5373a5438fa6
    schedule='Step 2 to 4. noutput=3 aout=0.024 (already written),0.027,1.1 (dummy) tout=3*1e100 foutput=fbackup=1000000000. One output when a crosses 0.027 per run, about 44343640 bytes.' ;;
 *) exit 2 ;;
esac
test ! -e "$reader/FAILED"
grep -Fxq "G451_LIVE_BUILT_$model" "$reader/COMPLETE"
grep -Fxq 00001 "$src/continuous/output_00001/COMPLETE"
reader_rev=$(cat "$reader/revision.txt")
cmp "$reader/source/patch/lagRamses/restore_hdf5.f90" <(git -C "$repo" show "$reader_rev:patch/lagRamses/restore_hdf5.f90")
if [[ $model == l ]];then
    grep -Fxq LAGRAMSES_POISSON_PHI_VALID_V1 "$src/continuous/output_00001/POISSON_PHI_VALID"
fi
grep -Fxq "G451_EXTENDED_VERIFIED $model" "$prod/COMPLETE"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_${build}/source/patch/lagRamses/amr_step.jaehyun.f90"
diff -qr "$src/ssp" "$prod/ssp"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
if [[ $3 == stage ]];then
    root=$(mktemp -d "$base/runs/g451_live_${model}_XXXXXXXX")
    cd "$root"
    echo "$rev" >revision.txt
    show g451_live.sbatch >job.sbatch
    show g451_stellar_ranks.py >compare.py
    show g451_live_header.py >g451_live_header.py
    show g451_live_audit.py >g451_live_audit.py
    show g451_live_metrics.py >g451_live_metrics.py
    show g451_repack.py >g451_repack.py
    show g451_hilbert.py >g451_hilbert.py
    git -C "$repo" show "$rev:patch/cuRamses/hilbert.f90" >hilbert.f90
    show zoom_hydro_runtime.sh >runtime.sh
    cat >parents.sha256 <<EOF
$artifacts  $reader/artifacts.sha256
$checkpoint  $src/continuous/output_00001/data_00001.h5
$exe  $reader/source/bin/ramses_final3d
$nml  $src/resume/effective.nml
38d1344066a0603f1925f2b35fd765588838de701f782f09626c875fe9ab4369  $src/cooling.sh
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$reader";sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
    cp "$reader/source/bin/ramses_final3d" "$src/cooling.sh" .
    ln -s "$src/ssp" .
    ln -s "$src"/ic[345] .
    ln -s "$src/resume" original
    mkdir reference doubled
    ln -s "$src/continuous/output_00001" reference/
    ln -s "$src/continuous/output_00001" doubled/
    for arm in reference doubled;do
        deck >"$arm/effective.nml"
        if [[ $tolerance == tight ]];then grep -Fxq ' epsilon=1.0d-8' "$arm/effective.nml";fi
        echo "$root/$arm/effective.nml" >>policy.txt
        for key in cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_fftw=.true. nrestart=1 \
            abort_on_mg_nonconvergence=.true. cooling=.true. metal=.true. agn=.true. sink=.true. \
            rt=.false. dust_mass_enabled=.false. levelmin=3 levelmax=10;do
            grep -Fxq " $key" "$arm/effective.nml"
        done
    done
    echo "Stellar restart control $model. Poisson tolerance $tolerance. $((ranks/2)) and $ranks MPI tasks, same binary. $schedule Two new outputs total (~85 MiB), no backups. Free bytes=$free." >>policy.txt
    sha256sum job.sbatch revision.txt policy.txt *.py hilbert.f90 *.sh ramses_final3d ssp/* ic*/* parents.sha256 \
        {reference,doubled}/effective.nml {reference,doubled}/output_00001/{data_00001.h5,COMPLETE} >inputs.sha256
    if [[ $model == l ]];then sha256sum reference/output_00001/POISSON_PHI_VALID >>inputs.sha256;fi
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$3
[[ $root == "$base"/runs/g451_live_"$model"_???????? ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
test "$SLURM_NTASKS" = "$ranks"
test "$SLURM_MEM_PER_CPU" = 2048
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$reader";sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
(cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
test original -ef "$src/resume"
test reference/output_00001 -ef "$src/continuous/output_00001"
test doubled/output_00001 -ef "$src/continuous/output_00001"
cmp "$reader/source/bin/ramses_final3d" ramses_final3d
cat policy.txt
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
out=$root
source runtime.sh
exe=ramses_final3d
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
if [[ $model == q ]];then
    unset RAR_QUMOND_SECANT_GUESS
    export RAR_QUMOND_EVOLVE_DT=0.0025 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
    export RAR_SINK_SITE_LEDGER=1
    markers=(RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_RESTART_CLOCK_V1 RAR_EARLY_GAS_REFINE RAR_QUMOND_EVOLVE_END_V1)
else
    unset RAR_BASE_TREE_AUDIT RAR_MERGED_AGN_INVENTORY
    export RAR_SINK_POSITION_LEDGER=1
    markers=('FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' RAR_LCDM_PRIMORDIAL_RESTART_TEST_V1
             'Poisson restart: valid phi marker found' RAR_SINK_TREE_APPEND_REBUILD_V1 RAR_LCDM_RESTORED_DM_V1)
fi
for arm in reference doubled;do
  (
    n=$ranks
    if [[ $arm == reference ]];then
        n=$((ranks/2))
        export RAR_HDF5_PRESERVE_HILBERT=1
        markers+=('saved Hilbert ownership')
    else
        export RAR_HDF5_PRESERVE_HILBERT=0 RAR_HDF5_REPARTITION_STELLAR=1
        markers+=("$repartition" 'Particle redistribution done.' RAR_LIVE_REPARTITION_V1
                  'Variable-ncpu restart block done, entering time step')
    fi
    cd "$root/$arm"
    env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
    cmp <(deck) effective.nml
    test ! -e output_00002
    srun --ntasks="$n" --cpus-per-task=1 --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores \
        --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
        "../$exe" effective.nml </dev/null >launcher.log 2>&1
    bash ../cooling.sh . "$n"
    for marker in 'Run completed' STELLAR_SOURCE_RESTART_IDENTITY_PASS "${markers[@]}";do grep -Fq "$marker" rank_0.log;done
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
    shopt -s nullglob
    dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
    test "${dumps[*]}" = 'output_00001 output_00002'
    test "${#backups[@]}" = 0
    test "${#logs[@]}" = "$n"
    grep -Fxq 00002 output_00002/COMPLETE
    test -s output_00002/data_00002.h5
  )
done
sha256sum {reference,doubled}/output_00002/* >raw.sha256
sha256sum {reference,doubled}/*.log >logs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB compare.py "$model" >comparison.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g451_live_header.py >header.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g451_live_metrics.py "$model" >metrics.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256 raw.sha256
grep -E 'RAR_LCDM_RESTORED_DM_V1|saved Hilbert ownership|RAR_.*REPARTITION_V1|Variable-ncpu restart block done|Particle redistribution done|STELLAR_SOURCE_RESTART_IDENTITY_PASS|Run completed' {reference,doubled}/rank_0.log >markers.txt
sha256sum job.sbatch revision.txt policy.txt claimed/jobid compare.py g451_live_*.py header.json metrics.json *.sh comparison.json \
    {reference,doubled}/{runtime.txt,effective.nml} markers.txt inputs.sha256 parents.sha256 logs.sha256 raw.sha256 >artifacts.sha256
echo "G451_LIVE_MEASURED_$model" >COMPLETE
