#!/bin/bash
#SBATCH --job-name=rar-g451-wide
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=00:35:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_wide_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_wide_%j.err
# Compare the precision of two observed momentum totals in a single update.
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
cmp "$0" <(show g451_wide.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/g451_step621_q_1804835
pack=$base/analysis/g451_migrate_1896632
grep -Fxq 'G451_STEP621_VERIFIED q' "$src/COMPLETE"
grep -Fxq G451_MIGRATION_VERIFIED_q_4_64 "$pack/COMPLETE"
test "$pack/original" -ef "$src/output_00004"
cmp "$src/zoom_hydro_runtime.sh" <(show zoom_hydro_runtime.sh)
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB g451_wide.py "$1"; }
if [[ $n == compare ]];then
    [[ $SLURM_NTASKS == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
    out=$base/analysis/g451_wide_$SLURM_JOB_ID
    mkdir "$out";cd "$out";cp "$0" job.sbatch;echo "$rev" >revision.txt
    trap 'echo "$LINENO" >FAILED' ERR
    for a in 16 64; do
        d=$3; id=$4; shift 2
        [[ $d == "$base"/runs/g451_wide_${a}_???????? && $id =~ ^[0-9]+$ ]]
        grep -Fxq "$id" "$d/claimed/jobid"
        grep -Fxq "$rev" "$d/revision.txt"
        grep -Fxq "G451_WIDE_MEASURED_$a" "$d/COMPLETE"
        (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 logs.sha256)
        ln -s "$d" "$a"
        sha256sum "$d"/{artifacts.sha256,measurement.json} >>parents.sha256
    done
    for f in effective.nml ramses_final3d zoom_hydro_runtime.sh g451_wide.py zoom_resume.py;do cmp "16/$f" "64/$f";done
    cmp <(grep '^RAR_' 16/runtime.txt) <(grep '^RAR_' 64/runtime.txt)
    cp 16/{g451_wide.py,zoom_resume.py,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
    sha256sum job.sbatch revision.txt parents.sha256 *.py >inputs.sha256
    py compare >comparison.json
    sha256sum --strict --status -c inputs.sha256 parents.sha256
    sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 comparison.json {16,64}/measurement.json >artifacts.sha256
    echo G451_WIDE_COMPARED >COMPLETE
    exit 0
fi
case $n in
 16) restart=$src; mem=20480 ;;
 64) restart=$pack; mem=8192 ;;
 *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
if [[ $3 == stage ]];then
    out=$(mktemp -d "$base/runs/g451_wide_${n}_XXXXXXXX")
    cd "$out"
    show g451_wide.sbatch >job.sbatch
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $src/artifacts.sha256
bbe8d8c153e4edaf4a5fcfe3be9280853e1c99394144bd76c417a4032271fee2  $src/checkpoint.sha256
4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  $src/ramses_final3d
43c7570fca6cf6fe8b474e2d8c495a278915cbe7049d74b4239b9766bb7d89a8  $pack/artifacts.sha256
7f3806ce964fe3238d4319fe2c3a22bc07cd449b91e8e447c148b225287b0b63  $pack/checkpoint.sha256
e7dce78f954588345aa05ca27e2ee66880f829d5bbf6a4e76c95ba21bdb5c890  $pack/effective.nml
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    (cd "$pack";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
    for dir in ic{8..12} ssp;do ln -s "$src/$dir" .;done
    ln -s "$restart/output_00004" .
    ln -s "$src/rank_0.log" historical.log
    cp "$src"/{ramses_final3d,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,zoom_hydro_runtime.sh} .
    for key in zoom_resume.py g451_wide.py; do show "$key" >"$key";done
    # Change only restart, step cap and dump clocks relative to the z39 deck.
    sed -e 's/nstepmax=1133$/nstepmax=622/' -e 's/aout=0.025000000000000001$/aout=1.1/' \
        -e '/^ *match_aout=.true.$/d' "$pack/effective.nml" >effective.nml
    cmp effective.nml <(sed -e 's/nrestart=3$/nrestart=4/' -e 's/foutput=621$/foutput=1000000000/' "$src/effective.nml")
    for key in nrestart=4 nstepmax=622 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_mond=.true. use_fftw=.true. \
        levelmin=8 levelmax=20 ngridtot=40000000 nparttot=4194304 nsubcycle=13*1 nremap=0 \
        cooling=.true. haardt_madau=.true. metal=.true. sink_AGN=.true. smbh=.true. \
        agn=.true. rt=.false. dust_mass_enabled=.false. eps_star=0.01 abort_on_mg_nonconvergence=.true.;do
        test "$(sed 's/^[[:space:]]*//' effective.nml |grep -Fxc "$key")" = 1
    done
    grep -aq RAR_RETURN_WIDE_V1 ramses_final3d
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$base/builds/peak_morton_1793072/source/patch/lagRamses/amr_step.jaehyun.f90"
    cat >policy.txt <<EOF
G451 QUMOND short restart, update 621, $n ranks at $mem MiB per CPU.
Effective namelist $out/effective.nml
Read $restart/output_00004 via link. No new output epochs.
noutput=1 aout=1.1 (dummy) tout=1e100 foutput=fbackup=1000000000.
Zero dumps or backups, 0 dump bytes. Reserve 4 GiB for code and logs. $free bytes available.
EOF
    sha256sum job.sbatch revision.txt parents.sha256 policy.txt *.py *.sh effective.nml ramses_final3d historical.log ssp/* >inputs.sha256
    cat policy.txt
    echo "$out"
    exit 0
fi
out=$3
[[ $out == "$base"/runs/g451_wide_${n}_???????? && $SLURM_NTASKS == "$n" && $SLURM_MEM_PER_CPU == "$mem" ]]
cd "$out"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
test output_00004 -ef "$restart/output_00004"
(cd "$restart";sha256sum --strict --status -c checkpoint.sha256)
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=1 RAR_RETURN_AUDIT_FROM=621
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
srun --mpi=pmi2 --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1 \
     --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*);backups=(backup_*);logs=(rank_*.log)
[[ ${dumps[*]} == output_00004 && ${#backups[@]} == 0 && ${#logs[@]} == "$n" ]]
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
sha256sum rank_*.log launcher.log >logs.sha256
py "$n" >measurement.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256
(cd "$restart";sha256sum --strict --status -c checkpoint.sha256)
sha256sum job.sbatch revision.txt claimed/jobid effective.nml policy.txt runtime.txt measurement.json inputs.sha256 parents.sha256 logs.sha256 >artifacts.sha256
echo "G451_WIDE_MEASURED_$n" >COMPLETE
