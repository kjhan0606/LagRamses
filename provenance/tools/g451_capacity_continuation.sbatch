#!/bin/bash
#SBATCH --job-name=rar-g451-capacity-cont
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_capacity_cont_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_capacity_cont_%j.err
# Advance both already saved capacity controls through a second restart.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/g451_original_capacity_YA3Wt3iQ
lsuite=$base/runs/g451_live_epoch_zGcfCtU2
qsuite=$base/runs/g451_live_epoch_asCoYWrs
rev=$1
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_capacity_continuation.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" |tail -1)
(( free > 2*1024**3 ))
parents(){
    (cd "$lsuite";grep -E '  (l/|l.bin|runtime.sh|cooling.sh)' inputs.sha256 |sha256sum --strict --status -c -)
    (cd "$qsuite";grep -E '  (b/|q.bin|runtime.sh|cooling.sh)' inputs.sha256 |sha256sum --strict --status -c -)
    sha256sum --strict --status -c parents.sha256
}
if [[ $2 == stage ]];then
    [[ $(cat "$old/submitted.txt") == 1923418 ]]
    root=$(mktemp -d "$base/runs/g451_capacity_cont_XXXXXXXX")
    echo "$root"
    cp "$0" "$root/job.sbatch"
    cd "$root"
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
06b90e546df9a4d89c3b658c9720d9d215243af7a5dd42068609b69e00760625  $lsuite/inputs.sha256
0aa08d8b057d54002cb6bec46dc09a8c20f4a5fdd933e959ddc826ec68d16903  $qsuite/inputs.sha256
96ec3089fe8640418a4833e77914f3137cdb9fa36be64aa2f3d9d6e2260d0892  $lsuite/l.bin
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  $qsuite/q.bin
EOF
    parents
    (cd "$old"
     echo '55f9e77c0b36f7a0ba0b240ce5b0d3bbbb8ce6e332b8420d801aa6fc76e84358  snapshots.sha256'|sha256sum --strict --status -c -
     echo '45fdd34354f1508fb753e06831fd808bc5ddc6a0fd932a7bb45bfe1b7a71af16  inputs.sha256'|sha256sum --strict --status -c -
     sha256sum --strict --status -c inputs.sha256 snapshots.sha256)
    grep -E '^[a-f0-9]{64}  [lq]/(control|expanded)/' "$old/snapshots.sha256" >seeds.sha256
    [[ $(wc -l <seeds.sha256) == 4 ]]
    for f in g451_original_capacity g451_cooling_reuse_compare g451_capacity_continuation test_g451_capacity_continuation; do
        show "provenance/tools/$f.py" >"$f.py"
    done
    for f in check_qumond_cosmo_step check_grafic_zoom_reader;do show "tests/$f.py" >"$f.py";done
    cp "$old"/{runtime.sh,cooling.sh} .
    for model in l q;do
        mkdir -p "$model"/{control,expanded}
        if [[ $model == l ]];then
            src=$lsuite/l; n=16; readout=3; before=0.027; target=0.028; cap=12; mond=.false.
        else
            src=$qsuite/b; n=4; readout=2; before=0.02024; target=0.02036; cap=20; mond=.true.
        fi
        ln -s "$src"/ic* "$src/ssp" "$model/"
        for arm in control expanded;do
            path=$model/$arm; name=output_0000$readout
            test ! -L "$old/$path/$name"
            cp -R --reflink=auto "$old/$path/$name" "$path/"
            grep -Fxq "0000$readout" "$path/$name/COMPLETE"
            test -z "$(find "$path/$name" -type l -print -quit)"
            deck=$path/effective.nml
            sed -e "s/^ nrestart=$((readout-1))$/ nrestart=$readout/" \
                -e "s/^ aout=$before$/ aout=$target/" "$old/$deck" >"$deck"
            slots=8; total=65536
            if [[ $model == q ]];then total=262144;fi
            if [[ $arm == expanded ]];then
                slots=2000
                if [[ $model == q ]];then total=4194304;fi
            fi
            for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_mond=$mond sink=.true. \
                use_fftw=.true. cooling=.true. metal=.true. haardt_madau=.true. eps_star=0.3 \
                agn=.true. bondi=.true. rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true. \
                levelmin=3 levelmax=10 match_aout=.true. noutput=1 nrestart=$readout nstepmax=$cap \
                aout=$target tout=1.0d100 foutput=1000000000 fbackup=1000000000 nsinkmax=$slots nparttot=$total;do
                grep -Fxq " $field" "$deck" || { echo "missing $field in $deck";exit 1; }
            done
            grep -Fq " feedback_mode='channel_resolved'" "$deck"
            echo "$root/$deck ranks=$n nrestart=$readout nstepmax=$cap noutput=1 aout=$target tout=1.0d100 nsinkmax=$slots nparttot=$total" >>policy.txt
        done
    done
    sha256sum --strict --status -c seeds.sha256
    echo "Second restart controls. Four new snapshots about 52 MiB each, 208 MiB total. Four isolated inputs. Zero backups. foutput=fbackup=1000000000. Free bytes $free." >>policy.txt
    sha256sum *.py *.sh */*/effective.nml job.sbatch revision.txt parents.sha256 policy.txt seeds.sha256 >inputs.sha256
    cat policy.txt
    exit 0
fi
root=$2
[[ $root == "$base"/runs/g451_capacity_cont_???????? && $SLURM_NTASKS == 16 && $SLURM_MEM_PER_CPU == 2048 ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/id
trap 'echo "$LINENO" >FAILED' ERR
sha256sum --strict --status -c inputs.sha256 seeds.sha256
parents
cat policy.txt
for model in l q;do
    out=$root/$model
    if [[ $model == l ]];then
        src=$lsuite/l; n=16; start=3; bin=$lsuite/l.bin
    else
        src=$qsuite/b; n=4; start=2; bin=$qsuite/q.bin
    fi
    for field in "$src"/ic* "$src/ssp"; do test "$out/${field##*/}" -ef "$field";done
    for arm in control expanded;do (
        source "$root/runtime.sh"
        cd "$out/$arm"
        export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_HDF5_PRESERVE_HILBERT=1
        export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
        if [[ $model == l ]];then
            unset RAR_BASE_TREE_AUDIT
            export RAR_SINK_POSITION_LEDGER=1
            test "$RAR_MERGED_AGN_INVENTORY" = 1
        else
            unset RAR_QUMOND_SECANT_GUESS
            export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
            export RAR_SINK_SITE_LEDGER=1
        fi
        env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' |LC_ALL=C sort >runtime.txt
        test ! -e rank_0.log
        srun --exact --ntasks="$n" --cpus-per-task=1 --mpi=pmi2 --cpu-bind=cores --distribution=block:block \
            --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$bin" effective.nml </dev/null >launcher.log 2>&1
        bash "$root/cooling.sh" . "$n"
        grep -Fq 'Run completed' rank_0.log
        if [[ $model == l ]];then grep -Fq 'FFT direct solve DONE' rank_0.log
        else grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log;fi
        grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
        shopt -s nullglob
        dumps=(output_*);backups=(backup_*);logs=(rank_*.log)
        [[ ${#dumps[@]} == 2 && ${#backups[@]} == 0 && ${#logs[@]} == "$n" ]]
        num=0000$((start+1))
        test ! -L "output_$num"
        grep -Fxq "$num" "output_$num/COMPLETE"
        test "$(stat -c %s "output_$num/data_$num.h5")" -lt 104857600
        cd "$root"
        sha256sum "$model/$arm/output_$num/data_$num.h5" >>snapshots.sha256
    );done
    cmp "$out"/{control,expanded}/runtime.txt
done
sha256sum */*/rank_*.log */*/runtime.txt >logs.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_capacity_continuation >tests.txt 2>&1
"$py" -sB g451_capacity_continuation.py >report.json
sha256sum --strict --status -c inputs.sha256 seeds.sha256 snapshots.sha256 logs.sha256
parents
sha256sum job.sbatch revision.txt inputs.sha256 seeds.sha256 snapshots.sha256 logs.sha256 tests.txt report.json >artifacts.sha256
echo G451_CAPACITY_CONTINUATION_EVALUATED >COMPLETE
