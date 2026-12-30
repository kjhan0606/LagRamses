#!/bin/bash
#SBATCH --job-name=rar-g451-visit
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_visit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_visit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
build=$base/builds/g451_visit_1896968
old=$base/runs/g451_step621_l_1804836
testdir=$base/runs/g451_scale_l_Z6yTUWH0
model=l
rev=$1
n=$2
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_visit.sbatch)
cmp "$build/g451_visit.f90" <(show g451_visit.f90)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case $n in
    8) restart=$base/runs/g451_extend_l_1804770;mem=16384 ;;
    32) restart=$base/analysis/g451_repack_1896246;mem=6144 ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 21474836480
if [[ $3 == stage ]];then
    out=$(mktemp -d "$base/runs/g451_visit_${n}_XXXXXXXX")
    cd "$out"
    show g451_visit.sbatch >job.sbatch
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
8bb8cd1b5ca1bc602cc714d1aee7d7787f6ffbcea6dad82eedfee3fecffac8d2  $build/artifacts.sha256
182fe66f0fce8519802db81efb0089428a8375e71eae7dd2d52ff645bf257448  $base/analysis/g451_repack_1896246/checkpoint.sha256
5c2670baf65b6bb1b55685ed5bfd46622b6cc91100ddc68adafaae4f9f4ed632  $base/runs/g451_extend_l_1804770/checkpoint.sha256
bb35a4fcf7642dbccf8611a8fd1d33ee6951ccd23be3299bcfc0144b391ac911  $old/effective.nml
59df082f50353175cfb83501574e2fe9e0376797206542e181984f5d78c0b186  $testdir/inputs.sha256
5d72e777a427d51baa5b49649baa48812dae8b609712856617582c47071cde64  $testdir/logs.sha256
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$build";grep -Fxq G451_VISIT_BUILT COMPLETE;sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256)
    (cd "$testdir";sha256sum --strict --status -c inputs.sha256 logs.sha256)
    cmp "$testdir/zoom_hydro_runtime.sh" "$old/zoom_hydro_runtime.sh"
    cmp "$testdir/zoom_hydro_runtime.sh" <(show zoom_hydro_runtime.sh)
    for name in ic{8..12} ssp;do ln -s "$testdir/$name" .;done
    ln -s "$restart/output_00003" .
    cp "$build/source/bin/ramses_final3d" .
    cp "$testdir"/{zoom_hydro_runtime.sh,reference.txt,check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
    ln -s "$testdir/rank_0.log" history32.log
    sed 's/nstepmax=576$/nstepmax=573/' "$testdir/effective.nml" >effective.nml
    cmp effective.nml <(sed -e 's/nstepmax=1084$/nstepmax=573/' -e 's/aout=0.020007157295233967$/aout=1.1/' \
        -e 's/ngridmax=5000000$/ngridmax=0/' -e 's/npartmax=32000000$/npartmax=0/' "$old/effective.nml")
    if [[ $n == 8 ]];then
        sed -e 's/nstepmax=1084$/nstepmax=573/' -e 's/aout=0.020007157295233967$/aout=1.1/' "$old/effective.nml" >effective.nml
    fi
    for key in nstepmax=573 nrestart=3 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        use_fftw=.true. levelmin=8 levelmax=20 ngridtot=40000000 nparttot=256000000 nsubcycle=13*1 \
        hydro=.true. pic=.true. use_mond=.false. cosmo=.true. poisson=.true. metal=.true. cooling=.true. \
        agn=.true. smbh=.true. eps_star=0.01 haardt_madau=.true. rt=.false. dust_mass_enabled=.false. \
        abort_on_mg_nonconvergence=.true.; do
        test "$(sed 's/^[[:space:]]*//' effective.nml|grep -Fxc "$key")" = 1
    done
    cat >policy.txt <<EOF
G451 LCDM diagnostic at step 572 from $restart/output_00003 on $n ranks, $mem MiB per CPU.
Effective input $out/effective.nml
One update to 573. noutput=1 dummy aout=1.1 tout=1e100 foutput=fbackup=1000000000.
Zero new dumps or backups. Two temporary particle tables of $((51043042*64)) bytes each.
Temporary bytes $((51043042*64*2)) plus 2 GiB for code and logs. Available $free bytes.
EOF
    sha256sum job.sbatch revision.txt parents.sha256 effective.nml policy.txt ramses_final3d reference.txt *.py *.sh ssp/* >inputs.sha256
    cat policy.txt
    exit 0
fi
out=$3
[[ $out == "$base"/runs/g451_visit_${n}_???????? && $SLURM_NTASKS == "$n" && $SLURM_MEM_PER_CPU == "$mem" ]]
cd "$out"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c parents.sha256 inputs.sha256
test output_00003 -ef "$restart/output_00003"
(cd "$restart";sha256sum --strict --status -c checkpoint.sha256)
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=1
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*);backups=(backup_*);logs=(rank_*.log)
[[ ${dumps[*]} == output_00003 && ${#backups[@]} == 0 && ${#logs[@]} == "$n" ]]
for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'STELLAR_SOURCE_RESTART_IDENTITY_PASS';do
    grep -Fq "$marker" rank_0.log
done
test "$(grep -c 'Time elapsed since last coarse step:' rank_0.log)" = 1
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
for phase in before_agn after_cooling;do
    files=(visits_${phase}_*.bin)
    [[ ${#files[@]} == "$n" ]]
    test "$(stat -c %s "${files[@]}"|awk '{s+=$1} END{printf "%.0f",s}')" = $((51043042*64))
done
sha256sum visits_*.bin >raw.sha256
sha256sum rank_*.log launcher.log >logs.sha256
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt policy.txt runtime.txt effective.nml claimed/jobid inputs.sha256 parents.sha256 raw.sha256 logs.sha256 >artifacts.sha256
echo "G451_VISIT_MEASURED_$n" >COMPLETE
