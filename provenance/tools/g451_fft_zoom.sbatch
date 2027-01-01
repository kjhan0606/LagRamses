#!/bin/bash
#SBATCH --job-name=rar-g451-fft-zoom
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=14G
#SBATCH --time=00:45:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_fft_zoom_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_fft_zoom_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
prior=$base/runs/g451_epoch_q_1801899
resume=$base/runs/g451_resume_q_1802555
baseline=$base/builds/g451_l13_q_birth_sync_1916390
reused=$base/builds/g451_q_fft_shared_1917557
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 4294967296
show(){ git -C "$repo" show "$rev:$1"; }

if [[ $mode == stage ]]; then
    cmp "$0" <(show provenance/tools/g451_fft_zoom.sbatch)
    root=$(mktemp -d "$base/analysis/g451_fft_zoom_input_XXXXXXXX")
    cd "$root"
    cp "$0" job.sbatch
    printf '%s\n' "$rev" >revision.txt
    for name in g451_fft_zoom g451_regrid g451_budget zoom_checkpoint_outlook; do
        show "provenance/tools/$name.py" >"$name.py"
    done
    for name in check_qumond_cosmo_step check_grafic_zoom_reader; do
        show "tests/$name.py" >"$name.py"
    done
    cat >parents.sha256 <<EOF
025e46c14f57ef7cffc91ac5407460530f6c200c45bf7bb0e80c26a996eb0c3f  $prior/artifacts.sha256
a0f81ebb4eaaece63a0e8fb4502c97c87ecc64841143270bfc41fa842aa596c9  $resume/inputs.sha256
5bbb988e79f8d35d6aa6abac30e81918bdc28fccf2b25f01e6405bee894cb715  $baseline/artifacts.sha256
6af9500c07321de0d4eabc9f7ed11a5daf6b0de2b2ab42f9edbf91b554e1c2e8  $reused/artifacts.sha256
EOF
    sha256sum --strict --status -c parents.sha256
    sed -e 's/nstepmax=321$/nstepmax=162/' -e 's/foutput=320$/foutput=1000000000/' \
        "$resume/effective.nml" >effective.nml
    for key in nrestart=1 nstepmax=162 noutput=1 aout=1.1 tout=1.0d100 \
        foutput=1000000000 fbackup=1000000000 hydro=.true. poisson=.true. \
        use_mond=.true. gpu_fft=.false. sink=.true. sink_AGN=.true. agn=.true. \
        cooling=.true. metal=.true. rt=.false. dust_mass_enabled=.false.; do
        grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
    done
    sha256sum job.sbatch revision.txt parents.sha256 effective.nml *.py >inputs.sha256
    printf '%s\n' "$root"
    exit 0
fi

root=$3
[[ $mode == replay && $root == "$base"/analysis/g451_fft_zoom_input_???????? ]]
[[ $SLURM_NTASKS == 16 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 14336 ]]
cd "$root"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
outdir=$base/analysis/g451_fft_zoom_$SLURM_JOB_ID
mkdir "$outdir"
trap 'printf "line %s\n" "$LINENO" >"$outdir/FAILED"' ERR
cp job.sbatch revision.txt parents.sha256 effective.nml inputs.sha256 "$outdir/"
cd "$outdir"
grep -Fxq 'G451_EPOCH_VERIFIED q' "$prior/COMPLETE"
grep -Fxq 'G451_RESUMED_VERIFIED q' "$resume/COMPLETE"
grep -Fxq G451_L13_Q_BIRTH_SYNC_BINARY_VERIFIED "$baseline/COMPLETE"
grep -Fxq G451_QUMOND_FFT_NATIVE_REPLAY_VERIFIED "$reused/COMPLETE"
(cd "$prior"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
(cd "$baseline"; sha256sum --strict --status -c artifacts.sha256)
(cd "$reused"; sha256sum --strict --status -c artifacts.sha256)
mapfile -t runtime_inputs < <(awk '$2=="effective.nml" || $2=="zoom_hydro_runtime.sh" || $2~/^ssp\//' "$resume/inputs.sha256")
[[ ${#runtime_inputs[@]} == 6 ]]
(cd "$resume"; printf '%s\n' "${runtime_inputs[@]}" | sha256sum --strict --status -c -)
input=$prior/output_00001/data_00001.h5
test "$(stat -Lc %s "$input")" = 10839950448
stat -Lc '%s %i %Y' "$input" >parent.stat
scontrol show hostnames "$SLURM_JOB_NODELIST" >hosts.txt
printf '%s\n' "$SLURM_TASKS_PER_NODE" >placement.txt

for arm in baseline_before reused baseline_after; do
    (
        out=$outdir/$arm
        mkdir -p "$out/output_00001"
        cd "$out"
        model=q
        for name in ic{8..12} ssp; do
            test -d "$resume/$name"
            ln -s "$resume/$name" .
        done
        for name in COMPLETE info_00001.txt header_00001.txt data_00001.h5; do
            ln -s "$prior/output_00001/$name" output_00001/
            test -f "output_00001/$name"
        done
        if [[ -f "$prior/output_00001/POISSON_PHI_VALID" ]]; then
            ln -s "$prior/output_00001/POISSON_PHI_VALID" output_00001/
        fi
        cp "$root/effective.nml" .
        build=$baseline
        if [[ $arm == reused ]]; then build=$reused; fi
        source "$resume/zoom_hydro_runtime.sh"
        export RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_GMRES_PROFILE=1 RAR_QUMOND_GUESS_SAMPLE=1
        env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
        ldd "$build/ramses_final3d" >libraries.txt
        if grep -Fq 'not found' libraries.txt; then exit 1; fi
        TIMEFORMAT='%3R'
        { time srun --mpi=pmi2 --cpu-bind=verbose,cores --distribution=block:block --kill-on-bad-exit=1 \
            --output=rank_%t.log --error=rank_%t.log "$build/ramses_final3d" effective.nml </dev/null; } \
            >launcher.log 2>timing.txt
        shopt -s nullglob
        outputs=(output_*); backups=(backup_*); logs=(rank_*.log)
        [[ "${outputs[*]}" == output_00001 && ${#backups[@]} == 0 && ${#logs[@]} == 16 ]]
        test output_00001/data_00001.h5 -ef "$input"
        grep -Fq 'Run completed' rank_0.log
        grep -Fq 'STELLAR_SOURCE_RESTART_IDENTITY_PASS' rank_0.log
        grep -Fq 'AGN checkpoint ledger restored: sinks=0' rank_0.log
        if grep -Eim 1 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|Too many iterations in solve_cooling|NaN_CHK.*= *[1-9]' rank_*.log; then
            exit 1
        fi
    )
done
cmp parent.stat <(stat -Lc '%s %i %Y' "$input")
env -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH \
    OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$root/g451_fft_zoom.py" . \
    >comparison.json
sha256sum *.txt *.sha256 parent.stat job.sbatch effective.nml comparison.json \
    */timing.txt */runtime.txt */libraries.txt */rank_*.log >artifacts.sha256
printf '%s\n' G451_QUMOND_FFT_ZOOM_MEASURED >COMPLETE
