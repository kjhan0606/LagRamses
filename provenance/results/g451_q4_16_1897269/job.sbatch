#!/bin/bash
#SBATCH --job-name=rar-g451-q4
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_%j.err
# Run updates 621--624 and write the synchronized endpoint for a spatial comparison.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
n=$2
model=q
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_q4.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/g451_step621_q_1804835
direct=$base/runs/g451_qdirect64_ADLJ07m8
ref=$base/runs/g451_wide_16_qBjPKOru
build=$base/builds/g451_qdirect_reader_1897171
case "$n" in
    16) mem=16384; preserve=1 ;;
    64) mem=4096; preserve=0 ;;
    *) exit 2 ;;
esac
grep -Fxq 'G451_STEP621_VERIFIED q' "$src/COMPLETE"
grep -Fxq G451_QDIRECT_VERIFIED_64 "$direct/COMPLETE"
grep -Fxq G451_WIDE_MEASURED_16 "$ref/COMPLETE"
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 51539607552
if [[ $3 == stage ]];then
    out=$(mktemp -d "$base/runs/g451_q4_${n}_XXXXXXXX")
    cd "$out"
    show g451_q4.sbatch >job.sbatch
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $src/artifacts.sha256
bbe8d8c153e4edaf4a5fcfe3be9280853e1c99394144bd76c417a4032271fee2  $src/checkpoint.sha256
d1d95906d67f0bfe2dee06692f9c6191ef3bebe03e0a16c4872c4fcb320a12d1  $direct/artifacts.sha256
4351743eea03c34befaf20dbc5bd02d4b66ce17987ad91dd54efaa082ced7aa3  $ref/artifacts.sha256
e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $build/artifacts.sha256
EOF
    sha256sum --strict --status -c parents.sha256
    for prior in "$src" "$direct" "$ref"; do
        (cd "$prior";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    done
    (cd "$build";sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256)
    cmp "$build/source/bin/ramses_final3d" "$direct/ramses_final3d"
    cp "$direct/ramses_final3d" .
    for dir in ic{8..12} ssp;do ln -s "$src/$dir" .;done
    ln -s "$src/output_00004" .
    for file in zoom_epoch.py peak_qpp_p3_epoch.py zoom_hydro_runtime.sh; do show "$file" >"$file";done
    cmp zoom_hydro_runtime.sh "$direct/zoom_hydro_runtime.sh"
    cmp "$direct/effective.nml" "$ref/effective.nml"
    sed -e 's/nstepmax=622$/nstepmax=625/' -e 's/foutput=1000000000$/foutput=625/' "$direct/effective.nml" >effective.nml
    cmp effective.nml <(sed -e 's/nrestart=3$/nrestart=4/' -e 's/foutput=621$/foutput=625/' \
        -e 's/nstepmax=622$/nstepmax=625/' "$src/effective.nml")
    for key in nrestart=4 nstepmax=625 noutput=1 aout=1.1 tout=1.0d100 foutput=625 fbackup=1000000000 \
        cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_mond=.true. use_fftw=.true. \
        omega_b=0.0493017 omega_m=0.0493017 omega_l=0.9506983 gamma=1.6666666666666667 \
        levelmin=8 levelmax=20 ngridtot=40000000 nparttot=4194304 nsubcycle=13*1 nremap=0 \
        rar_composite_birth=.true. m_refine=32768.,4096.,512.,64.,9*8. \
        cooling=.true. haardt_madau=.true. metal=.true. sink_AGN=.true. smbh=.true. \
        agn=.true. rt=.false. dust_mass_enabled=.false. eps_star=0.01 abort_on_mg_nonconvergence=.true.;do
        test "$(sed 's/^[[:space:]]*//' effective.nml |grep -Fxc "$key")" = 1
    done
    grep -aq RAR_RETURN_WIDE_V1 ramses_final3d
    grep -aq RAR_QUMOND_REPARTITION_V1 ramses_final3d
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_1793072/source/patch/lagRamses/amr_step.jaehyun.f90"
    cat >policy.txt <<EOF
G451 short QUMOND hydro restart at z=48.98211316. $n ranks, $mem MiB per rank, preserve Hilbert $preserve.
Effective namelist $out/effective.nml
Input $src/output_00004 linked. Four updates to step 625.
noutput=1 aout=1.1 (dummy) tout=1e100 foutput=625 fbackup=1000000000.
One temporary dump at step 625, no backups. Estimate 10865654568 bytes plus 2 GiB for code and logs. Free $free bytes.
EOF
    sha256sum job.sbatch revision.txt parents.sha256 policy.txt *.py *.sh effective.nml ramses_final3d ssp/* >inputs.sha256
    cat policy.txt
    exit 0
fi
out=$3
[[ $out == "$base"/runs/g451_q4_${n}_???????? && $SLURM_NTASKS == "$n" && $SLURM_MEM_PER_CPU == "$mem" ]]
cd "$out"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
test output_00004 -ef "$src/output_00004"
test ! -e output_00005
(cd "$src";sha256sum --strict --status -c checkpoint.sha256)
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT="$preserve" RAR_RETURN_AUDIT_FROM=621 RAR_STELLAR_BIRTH_LEDGER=1
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
srun --mpi=pmi2 --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1 \
     --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*);backups=(backup_*);logs=(rank_*.log)
[[ ${dumps[*]} == 'output_00004 output_00005' && ${#backups[@]} == 0 && ${#logs[@]} == "$n" ]]
test ! -L output_00005
grep -Fxq 00005 output_00005/COMPLETE
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
for marker in 'FFTW3 CPU direct Poisson solver enabled' 'HDF5 AMR restore done.' 'HDF5 hydro restore done.' \
    'HDF5 poisson restore done.' 'HDF5 particle restore done.' 'STELLAR_SOURCE_RESTART_IDENTITY_PASS' \
    'RAR_QUMOND_FFT_PRECOND_V1' 'Run completed'; do grep -Fq "$marker" rank_0.log;done
test "$(grep -c 'Time elapsed since last coarse step:' rank_0.log)" = 4
sha256sum rank_*.log launcher.log >logs.sha256
sha256sum output_00005/* >raw.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB zoom_epoch.py measure q output_00005/data_00005.h5 --cap 20 --qumond-step 625 >summary.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256 raw.sha256
(cd "$src";sha256sum --strict --status -c checkpoint.sha256)
sha256sum job.sbatch revision.txt claimed/jobid effective.nml policy.txt runtime.txt summary.json inputs.sha256 parents.sha256 logs.sha256 raw.sha256 >artifacts.sha256
echo "G451_Q4_MEASURED_$n" >COMPLETE
