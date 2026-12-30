#!/bin/bash
#SBATCH --job-name=rar-g451-star-ranks
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:08:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_ranks_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_ranks_%j.err
# Use the actual G451 binaries in a same-allocation comparison of stellar controls.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_stellar_ranks.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case $model in
 q) src=$base/runs/peak_qmpi_1791735
    pack=$base/analysis/g451_star_layout_1896170
    layout=$pack/q
    grep -Fxq G451_STAR_LAYOUT_VERIFIED "$pack/COMPLETE"
    artifacts=596d634bdeb469357a2600cbe478a4e6dfdac620240e3248601a0c6609442e27
    checkpoint=65ec6eccd00622bf110e83116c108b4be5a41afb212104cee7667a9e271f3b80
    prod=$base/runs/g451_extend_q_1804769
    build=1793072; ranks=8
    exe=4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9
    nml=4758b1f8db2d80b49c4aeb3215b977f04331277fd8fb2978a865eb2de7943fb0
    schedule='Step 192 to 200. noutput=1 aout=1.1 (dummy) tout=1e100 foutput=200 fbackup=1000000000. One step-200 output per run, about 44502840 bytes.' ;;
 l) src=$base/runs/peak_l_p3r_AddKbgNh
    pack=$base/analysis/g451_repack_1896426
    layout=$pack
    grep -Fxq G451_REPACK_VERIFIED_l_16 "$pack/COMPLETE"
    artifacts=5540062777cd5ce75591e9aa8143e2f90e9059bdc5095997274aa3d120749fda
    checkpoint=50e4a8f793054a36e7d04444c71215f1c9d1a8f1425ebe90706785f23da6c6cd
    prod=$base/runs/g451_extend_l_1804770
    build=1791971; ranks=16
    exe=7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104
    nml=2a1d37294dfb5d0812625d80008de713f6ccd3ca53253f91db7e5373a5438fa6
    schedule='Step 2 to 4. noutput=3 aout=0.024 (already written),0.027,1.1 (dummy) tout=3*1e100 foutput=fbackup=1000000000. One output when a crosses 0.027 per run, about 44343640 bytes.' ;;
 *) exit 2 ;;
esac
test ! -e "$pack/FAILED"
test "$layout/original" -ef "$src/continuous/output_00001"
if [[ $model == l ]]; then
    cmp "$layout/original/POISSON_PHI_VALID" "$layout/output_00001/POISSON_PHI_VALID"
fi
grep -Fxq "G451_EXTENDED_VERIFIED $model" "$prod/COMPLETE"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_${build}/source/patch/lagRamses/amr_step.jaehyun.f90"
diff -qr "$src/ssp" "$prod/ssp"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
if [[ $3 == stage ]];then
    root=$(mktemp -d "$base/runs/g451_star_ranks_${model}_XXXXXXXX")
    cd "$root"
    echo "$rev" >revision.txt
    show g451_stellar_ranks.sbatch >job.sbatch
    show g451_stellar_ranks.py >compare.py
    show g451_repack.py >g451_repack.py
    show g451_hilbert.py >g451_hilbert.py
    git -C "$repo" show "$rev:patch/cuRamses/hilbert.f90" >hilbert.f90
    show zoom_hydro_runtime.sh >runtime.sh
    cat >parents.sha256 <<EOF
$artifacts  $pack/artifacts.sha256
$checkpoint  $pack/checkpoint.sha256
$exe  $prod/ramses_final3d
$nml  $src/resume/effective.nml
38d1344066a0603f1925f2b35fd765588838de701f782f09626c875fe9ab4369  $src/cooling.sh
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$pack";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256 parents.sha256)
    cp "$prod/ramses_final3d" "$src/cooling.sh" "$layout/layout.json" .
    ln -s "$src/ssp" .
    ln -s "$src"/ic[345] .
    ln -s "$src/resume" original
    mkdir reference doubled
    ln -s "$src/continuous/output_00001" reference/
    ln -s "$layout/output_00001" doubled/
    for arm in reference doubled;do
        cp "$src/resume/effective.nml" "$arm/"
        echo "$root/$arm/effective.nml" >>policy.txt
        for key in cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_fftw=.true. nrestart=1 \
            abort_on_mg_nonconvergence=.true. cooling=.true. metal=.true. agn=.true. sink=.true. \
            rt=.false. dust_mass_enabled=.false. levelmin=3 levelmax=10;do
            grep -Fxq " $key" "$arm/effective.nml"
        done
    done
    echo "Stellar restart control $model. $((ranks/2)) and $ranks MPI tasks, same binary. $schedule Two new outputs total (~85 MiB), no backups. Free bytes=$free." >>policy.txt
    sha256sum job.sbatch revision.txt layout.json policy.txt *.py hilbert.f90 *.sh ramses_final3d ssp/* ic*/* parents.sha256 \
        {reference,doubled}/effective.nml {reference,doubled}/output_00001/{data_00001.h5,COMPLETE} >inputs.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$3
[[ $root == "$base"/runs/g451_star_ranks_"$model"_???????? ]]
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
(cd "$pack";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256 parents.sha256)
(cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
test original -ef "$src/resume"
test reference/output_00001 -ef "$src/continuous/output_00001"
test doubled/output_00001 -ef "$layout/output_00001"
cmp "$prod/ramses_final3d" ramses_final3d
cat policy.txt
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
out=$root
source runtime.sh
exe=ramses_final3d
if [[ $model == l && ${4:-} == trace ]]; then
    d=$base/builds/peak_morton_1791971
    (cd "$d"
     grep -Fxq 057190887c8c7136747de8c7921b309fee187268 revision.txt
     echo '914ab27ccebe4e7c7d01c8c438e8cc869c3ac32f934e3321f8ba248ebcb5ed6d  artifacts.sha256'|sha256sum --strict --status -c -
     sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
    cmp ramses_final3d "$d/source/bin/ramses_final3d"
    mpiifx --version >compiler.txt
    cmp compiler.txt "$d/compiler.txt"
    show g451_trace_centre.py >g451_trace_centre.py
    git -C "$repo" show "$rev:patch/lagRamses/sink_particle.kjhan.f90" >sink_particle.kjhan.f90
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB g451_trace_centre.py "$d" >commands.txt
    sha256sum trace3d trace.f90 compiler.txt commands.txt g451_trace_centre.py sink_particle.kjhan.f90 >trace.sha256
    exe=trace3d
fi
export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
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
             'Poisson restart: valid phi marker found' RAR_SINK_TREE_APPEND_REBUILD_V1)
fi
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
for arm in reference doubled;do
  (
    n=$ranks
    if [[ $arm == reference ]]; then n=$((ranks/2));fi
    cd "$root/$arm"
    cmp "$src/resume/effective.nml" effective.nml
    test ! -e output_00002
    srun --ntasks="$n" --cpus-per-task=1 --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores \
        --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
        "../$exe" effective.nml </dev/null >launcher.log 2>&1
    bash ../cooling.sh . "$n"
    for marker in 'Run completed' STELLAR_SOURCE_RESTART_IDENTITY_PASS 'saved Hilbert ownership' "${markers[@]}";do grep -Fq "$marker" rank_0.log;done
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
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256 raw.sha256
sha256sum job.sbatch revision.txt policy.txt layout.json claimed/jobid compare.py *.sh comparison.json \
    runtime.txt {reference,doubled}/effective.nml inputs.sha256 parents.sha256 logs.sha256 raw.sha256 >artifacts.sha256
echo "G451_STELLAR_RANKS_MEASURED_$model" >COMPLETE
