#!/bin/bash
#SBATCH --job-name=rar-g451-star-fft
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G
#SBATCH --time=00:12:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_fft_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_fft_%j.err
# Short stellar restart on an archived test mesh, using both G451 binaries.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
prior=$base/runs/peak_qmpi_1791735
prod=$base/runs/g451_extend_q_1804769
build=$base/builds/g451_fft_check_1895905
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_star_fft.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
grep -Fxq QUMOND_MPI_POP_EVOLVED "$prior/COMPLETE"
grep -Fxq 'G451_EXTENDED_VERIFIED q' "$prod/COMPLETE"
grep -Fxq G451_FFT_CHECK_VERIFIED "$build/COMPLETE"
grep -Fxq 828d85c34e75daad15870b2d861f98ee03451be8 "$build/revision.txt"
cmp "$build/qumond_composite.f90" <(git -C "$repo" show "$rev:patch/lagRamses/qumond_composite.f90")
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_1793072/source/patch/lagRamses/amr_step.jaehyun.f90"
diff -qr "$prior/ssp" "$prod/ssp"
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt 2147483648
if [[ $2 == stage ]];then
    root=$(mktemp -d "$base/runs/g451_star_fft_XXXXXXXX")
    cd "$root"
    echo "$rev" >revision.txt
    show tools/g451_star_fft.sbatch >job.sbatch
    show tools/g451_star_fft.py >compare.py
    show tools/zoom_hydro_runtime.sh >runtime.sh
    for f in fields.py ledger.py;do show "results/peak_qmpi_check_1791736/$f" >"$f";done
    cat >parents.sha256 <<EOF
28ed964b9374fd81ac0f594a928c5bc2e9e47a4151fa2155015283ee792da55f  $prior/artifacts.sha256
4758b1f8db2d80b49c4aeb3215b977f04331277fd8fb2978a865eb2de7943fb0  $prior/resume.nml
437b6a0481924db41b157cf7f87a60b2c6db4383ea86b2917b0744b9da88ba4d  $prior/continuous/output_00001/data_00001.h5
4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  $prod/ramses_final3d
43aef92fa8ed5762d7cc09f83205a1dff434eb55b15e6bd79158bf9ba92d2166  $build/artifacts.sha256
a553e0aaa1aa941f22dfe72fce35802f507f939faaf95f0294f8ee93bc877753  $build/ramses_final3d
EOF
    sha256sum --strict --status -c parents.sha256
    cp "$prior/cooling.sh" .
    cp "$prior/sources.json" .
    for arm in reference sparse;do
        mkdir -p "$arm/resume"
        ln -s "$prior"/{continuous,ic3,ic4,ic5,ssp} "$arm/"
        ln -s ../sources.json "$arm/"
        ln -s ../continuous/output_00001 "$arm/resume/"
        cp "$prior/resume.nml" "$arm/resume/effective.nml"
        binary=$prod
        if [[ $arm == sparse ]];then binary=$build;fi
        cp "$binary/ramses_final3d" "$arm/"
        cmp "$arm/resume/effective.nml" "$prior/resume.nml"
        echo "$root/$arm/resume/effective.nml" >>policy.txt
    done
    echo "Synthetic QUMOND stellar restart 192 to 200. L3 to L10. noutput=1 aout=1.1 tout=1e100 foutput=200 fbackup=1000000000. One step-200 dump each (~44502856 bytes), two total (~85 MiB), no backups. Free bytes=$free." >>policy.txt
    echo "Hydro, gas cooling, stellar returns and metals, AGN and sinks on. Dust and radiation transport off. No existing sink. No change to G451 ICs, production jobs or checkpoint." >>policy.txt
    sha256sum job.sbatch revision.txt policy.txt *.sh *.py sources.json parents.sha256 */resume/effective.nml */ramses_final3d >inputs.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$2
[[ $root == "$base"/runs/g451_star_fft_???????? ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
test "$SLURM_NTASKS" = 4
test "$SLURM_MEM_PER_CPU" = 3072
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$prior"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 initial.sha256 logs.sha256)
(cd "$build"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cat policy.txt
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
for arm in reference sparse;do
  (
    out=$root/$arm
    model=q
    for f in continuous ic{3..5} ssp;do test "$arm/$f" -ef "$prior/$f";done
    test "$arm/resume/output_00001" -ef "$prior/continuous/output_00001"
    test ! -e "$arm/resume/output_00002"
    cmp "$arm/resume/effective.nml" "$prior/resume.nml"
    source runtime.sh
    # Use the step size, cloud size and initial guess of the stellar control.
    unset RAR_QUMOND_SECANT_GUESS
    export RAR_QUMOND_EVOLVE_DT=0.0025 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
    export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_HDF5_PRESERVE_HILBERT=1
    export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
    if [[ $arm == sparse ]];then export RAR_QUMOND_SPARSE_FFT=1;fi
    cd "$out/resume"
    env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
    srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
        ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
    bash ../../cooling.sh . 4
    for marker in 'Run completed' STELLAR_SOURCE_RESTART_IDENTITY_PASS RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_RESTART_CLOCK_V1 RAR_EARLY_GAS_REFINE;do grep -Fq "$marker" rank_0.log;done
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]' rank_*.log;then exit 1;fi
    shopt -s nullglob
    dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
    test "${dumps[*]}" = 'output_00001 output_00002'
    test "${#backups[@]}" = 0
    test "${#logs[@]}" = 4
    grep -Fxq 00002 output_00002/COMPLETE
    test -s output_00002/data_00002.h5
  )
done
sha256sum */resume/output_00002/* >raw.sha256
sha256sum */resume/*.log >logs.sha256
py compare.py >pair.json
for arm in reference sparse;do
    (cd "$arm"; py ../ledger.py >ledger.json; py ../fields.py --primordial-mpi >fields.json)
done
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256 raw.sha256
sha256sum job.sbatch revision.txt policy.txt claimed/jobid *.py *.sh *.json */*.json */resume/runtime.txt */resume/effective.nml \
    inputs.sha256 parents.sha256 logs.sha256 raw.sha256 >artifacts.sha256
echo G451_STAR_FFT_VERIFIED >COMPLETE
