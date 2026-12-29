#!/bin/bash
#SBATCH --job-name=rar-g451-control
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=01:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_control_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
prior=$base/runs/g451_extend_q_1804769
trial=$base/builds/g451_balance_build_1892149
rev=${1:?revision}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_control.sbatch")
old=$base/runs/g451_balance_hcU00Tu1
audit=$base/analysis/g451_scale_check_1895780
grep -Fxq 1892173 "$old/claimed/jobid"
test -f "$old/FAILED" && test ! -e "$old/reference/rank_0.log" || exit 1
echo "10bf3f462fff08aefedaa1dc3065984ff3cc7fc2a74729fdf93d342071d8e760  $audit/parents.sha256" |sha256sum --strict --status -c -
(cd "$audit"; sha256sum --strict --status -c parents.sha256)
(cd "$old"; sha256sum --strict --status -c staged.sha256 donors.sha256)
if [[ $2 == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_control_XXXXXXXX")
    cp "$0" "$root/job.sbatch"
    cd "$root"
    echo "$rev" >revision.txt
    ln -s "$old/balanced" .
    cp "$old"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py,g451_balance.py,parent_cells.csv.gz,zoom_hydro_runtime.sh,zoom_resume.py} .
    mkdir -p reference/output_00003
    cp "$old"/reference/{ramses_final3d,effective.nml} reference/
    cmp reference/effective.nml balanced/effective.nml
    cmp reference/ramses_final3d balanced/ramses_final3d
    for link in ssp ic{8..12} output_00003/{COMPLETE,info_00003.txt,data_00003.h5}; do
        ln -s "$prior/$link" "reference/$link"
    done
    for line in nrestart=3 nstepmax=484 noutput=1 foutput=1000000000 fbackup=1000000000 tout=1.0d100 aout=1.1 \
        ngridtot=40000000 nparttot=4194304 levelmin=8 levelmax=20 nremap=0 use_mond=.true. use_fftw=.true. \
        hydro=.true. poisson=.true. pic=.true. sink=.true. eps_star=0.01 abort_on_mg_nonconvergence=.true. \
        cooling=.true. haardt_madau=.true. metal=.true. agn=.true. smbh=.true. rt=.false. dust_mass_enabled=.false.; do
        grep -Fxq "$line" <(sed 's/^ *//' reference/effective.nml)
    done
    free=$(df -B1 --output=avail .|tail -1)
    test "$free" -gt 4294967296
    {
        echo "G451 QUMOND short reference run on 16 ranks for the incomplete comparison in 1892173."
        echo "Compare matched cells only. The balanced run failed its global momentum check and ran in another allocation."
        echo "Effective input $root/reference/effective.nml"
        echo "Read step 480 through links to 10852315008 bytes. Four gas updates. No scheduled epochs."
        echo "noutput=1 dummy aout=1.1 tout=1e100. foutput=fbackup=1000000000. Zero dumps or backups. 0 new dump bytes."
        echo "4 GiB allowance for executable and logs. Free bytes $free."
    } >policy.txt
    sha256sum job.sbatch revision.txt policy.txt *.py *.sh parent_cells.csv.gz reference/{effective.nml,ramses_final3d} >inputs.sha256
    sha256sum "$audit/parents.sha256" "$old"/{staged.sha256,donors.sha256,balanced/runtime.txt} >parents.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$2
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g451_control_[A-Za-z0-9]{8}$ ]]
[[ $SLURM_NTASKS == 16 && $SLURM_MEM_PER_CPU == 20480 && $SLURM_CPUS_PER_TASK == 1 ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >"$root/FAILED"' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
test balanced -ef "$old/balanced"
cmp reference/ramses_final3d balanced/ramses_final3d
cmp reference/effective.nml balanced/effective.nml
(cd "$prior"; grep -Fxq 'G451_EXTENDED_VERIFIED q' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 checkpoint.sha256 logs.sha256)
(cd "$trial"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
test "$(df -B1 --output=avail . | tail -1)" -gt 4294967296
cat policy.txt
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
py g451_balance.py check "$prior/output_00003/data_00003.h5"
for arm in reference; do
    (
        cd "$arm"
        out=$PWD
        model=q
        for link in ssp ic{8..12} output_00003/{COMPLETE,info_00003.txt,data_00003.h5}; do
            test -e "$link" && test -L "$link" || exit 1
            test "$(realpath "$link")" = "$(realpath "$prior/$link")"
        done
        source "$root/zoom_hydro_runtime.sh"
        export RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_GUESS_SAMPLE=1
        export RAR_QUMOND_REGRID_GUESS=1 RAR_QUMOND_REGRID_SECANT=1 RAR_QUMOND_REGRID_GAS_HISTORY=1
        export RAR_G451_TRIAL=0
        grep -Fxq ' nstepmax=484' effective.nml
        env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
        cmp <(grep '^RAR_' runtime.txt) <(grep '^RAR_' "$old/balanced/runtime.txt" |sed 's/^RAR_G451_TRIAL=1$/RAR_G451_TRIAL=0/')
        TIMEFORMAT='%3R'
        { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
            --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } \
            >launcher.log 2>timing.txt
        shopt -s nullglob
        outputs=(output_*); backups=(backup_*); logs=(rank_*.log)
        test "${outputs[*]}" = output_00003
        test "${#backups[@]}" = 0
        test "${#logs[@]}" = 16
        grep -Fq 'Run completed' rank_0.log
        grep -Fq 'RAR_QUMOND_FFT_PRECOND_V1' rank_0.log
        for file in "${logs[@]}"; do
            if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$file"; then
                exit 1
            fi
        done
        reader=zoom_resume.py
        py "../$reader" compare q "$prior" output_00003/data_00003.h5 >overlap.json
        sha256sum runtime.txt rank_*.log launcher.log timing.txt overlap.json >logs.sha256
        echo "$arm passed restart comparison"
    )
    py g451_balance.py arm "$arm" >"$arm/check.json"
done
py g451_balance.py >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$prior"; sha256sum --strict --status -c checkpoint.sha256)
sha256sum claimed/jobid job.sbatch inputs.sha256 parents.sha256 policy.txt revision.txt comparison.json \
    reference/{check.json,logs.sha256,effective.nml,runtime.txt,overlap.json,timing.txt} >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_CONTROL_SPATIAL_CHECK_ONLY >COMPLETE
