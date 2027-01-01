#!/bin/bash
#SBATCH --job-name=rar-g451-original-capacity
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_original_capacity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_original_capacity_%j.err
# Small restart controls for the two original G451 LLF executables.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
lsuite=$base/runs/g451_live_epoch_zGcfCtU2
qsuite=$base/runs/g451_live_epoch_asCoYWrs
seed=$base/runs/peak_l_p3r_AddKbgNh/continuous/output_00001
rev=$1
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_original_capacity.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*1024**3 ))
check_inputs(){
    sha256sum --strict --status -c parents.sha256
    (cd "$lsuite"; grep -E '  (l/|l.bin|runtime.sh|cooling.sh)' inputs.sha256 | sha256sum --strict --status -c -)
    (cd "$qsuite"; grep -E '  (b/|q.bin|runtime.sh|cooling.sh)' inputs.sha256 | sha256sum --strict --status -c -)
    grep -Fxq LAGRAMSES_POISSON_PHI_VALID_V1 "$seed/POISSON_PHI_VALID"
    grep -Fxq 00001 "$seed/COMPLETE"
}
if [[ $2 == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_original_capacity_XXXXXXXX")
    echo "$root"
    cp "$0" "$root/job.sbatch"
    cd "$root"
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
06b90e546df9a4d89c3b658c9720d9d215243af7a5dd42068609b69e00760625  $lsuite/inputs.sha256
0aa08d8b057d54002cb6bec46dc09a8c20f4a5fdd933e959ddc826ec68d16903  $qsuite/inputs.sha256
0525ae3d08493f4c1522d73470a5013429b5145909007f731d0763fa65e1c630  $seed/data_00001.h5
EOF
    check_inputs
    for f in g451_original_capacity g451_cooling_reuse_compare; do show "provenance/tools/$f.py" >"$f.py"; done
    for f in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$f.py" >"$f.py"; done
    cp "$lsuite/"{runtime.sh,cooling.sh} .
    mkdir -p {l,q}/{cut,control,expanded}
    ln -s "$seed" l/cut/output_00001
    for model in l q; do
        if [[ $model == l ]]; then
            src=$lsuite/l
            ln -s "$src/"{ic3,ic4,ssp} l/
            midpoint=0.026; final=0.027; first=1; n=16; cap=12
        else
            src=$qsuite/b
            ln -s "$src/"{ic3,ic4,ic5,ssp} q/
            midpoint=0.02012; final=0.02024; first=0; n=4; cap=20
        fi
        cp "$src/cut/effective.nml" "$model/cut/"
        cp "$src/resume/effective.nml" "$model/control/"
        if [[ $model == q ]]; then
            for arm in cut control; do
                sed -i 's/^ nparttot=65536$/ nparttot=262144\n npartmax_auto=.false./' "$model/$arm/effective.nml"
                grep -Fxq ' nparttot=262144' "$model/$arm/effective.nml"
            done
        fi
        sed -e 's/^ nsinkmax=8$/ nsinkmax=2000/' -e 's/^ nparttot=262144$/ nparttot=4194304/' \
            "$model/control/effective.nml" >"$model/expanded/effective.nml"
        for arm in cut control expanded; do
            readout=$first; a=$midpoint; slots=8
            if [[ $arm != cut ]]; then
                readout=$((first+1)); a=$final
                ln -s "../cut/output_0000$readout" "$model/$arm/output_0000$readout"
            fi
            if [[ $arm == expanded ]]; then slots=2000; fi
            deck=$model/$arm/effective.nml
            for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.true. agn=.true. \
                use_fftw=.true. cooling=.true. metal=.true. eps_star=0.3 rt=.false. dust_mass_enabled=.false. \
                abort_on_mg_nonconvergence=.true. levelmin=3 levelmax=10 match_aout=.true. noutput=1 \
                nrestart=$readout nstepmax=$cap aout=$a tout=1.0d100 foutput=1000000000 fbackup=1000000000 nsinkmax=$slots; do
                grep -Fxq " $field" "$deck" || { echo "missing $field in $deck"; exit 1; }
            done
            echo "$root/$deck ranks=$n nrestart=$readout nstepmax=$cap noutput=1 aout=$a tout=1.0d100 nsinkmax=$slots" >>policy.txt
        done
    done
    grep -Fxq ' nparttot=4194304' q/expanded/effective.nml
    echo "Short hydro restarts. Six outputs at about 52 MiB each, total 312 MiB. foutput=fbackup=1000000000, zero backups. Free bytes $free." >>policy.txt
    sha256sum *.py *.sh */*/effective.nml job.sbatch revision.txt parents.sha256 policy.txt >inputs.sha256
    cat policy.txt
    exit 0
fi
root=$2
[[ $root == "$base"/runs/g451_original_capacity_???????? && $SLURM_NTASKS == 16 && $SLURM_MEM_PER_CPU == 2048 ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/id
trap 'echo "$LINENO" >FAILED' ERR
sha256sum --strict --status -c inputs.sha256
check_inputs
cat policy.txt
for model in l q; do
    out=$root/$model
    if [[ $model == l ]]; then
        src=$lsuite/l; n=16; first=1; bin=$lsuite/l.bin
    else
        src=$qsuite/b; n=4; first=0; bin=$qsuite/q.bin
    fi
    for field in "$src"/ic* "$src/ssp"; do test "$out/${field##*/}" -ef "$field"; done
    for arm in cut control expanded; do (
        source "$root/runtime.sh"
        cd "$out/$arm"
        export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
        export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
        if [[ $model == l ]]; then
            unset RAR_BASE_TREE_AUDIT
            export RAR_SINK_POSITION_LEDGER=1
            test "$RAR_MERGED_AGN_INVENTORY" = 1
        else
            unset RAR_QUMOND_SECANT_GUESS
            export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
            export RAR_SINK_SITE_LEDGER=1
        fi
        start=$first
        if [[ $arm != cut ]]; then
            start=$((first+1))
            test "output_0000$start" -ef "$out/cut/output_0000$start"
            export RAR_HDF5_PRESERVE_HILBERT=1
        elif [[ $model == l ]]; then
            test output_00001 -ef "$seed"
            export RAR_HDF5_PRESERVE_HILBERT=0 RAR_HDF5_REPARTITION_STELLAR=1
        fi
        env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
        test ! -e rank_0.log
        srun --exact --ntasks="$n" --cpus-per-task=1 --mpi=pmi2 --cpu-bind=cores --distribution=block:block \
            --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$bin" effective.nml </dev/null >launcher.log 2>&1
        bash "$root/cooling.sh" . "$n"
        grep -Fq 'Run completed' rank_0.log
        if [[ $model == l ]]; then grep -Fq 'FFT direct solve DONE' rank_0.log
        else grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log; fi
        if (( start )); then grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log; fi
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
        shopt -s nullglob
        dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
        [[ ${#dumps[@]} == $((1+(start>0))) && ${#backups[@]} == 0 && ${#logs[@]} == "$n" ]]
        num=0000$((start+1))
        test ! -L "output_$num"
        grep -Fxq "$num" "output_$num/COMPLETE"
        test "$(stat -c %s "output_$num/data_$num.h5")" -lt 104857600
        cd "$root"
        sha256sum "$model/$arm/output_$num/data_$num.h5" >>snapshots.sha256
    ); done
done
sha256sum */*/rank_*.log */*/runtime.txt >logs.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_original_capacity.py >result.json
sha256sum --strict --status -c inputs.sha256 snapshots.sha256 logs.sha256
check_inputs
sha256sum job.sbatch revision.txt inputs.sha256 snapshots.sha256 logs.sha256 result.json >artifacts.sha256
echo G451_ORIGINAL_CAPACITY_VERIFIED >COMPLETE
