#!/bin/bash
#SBATCH --job-name=rar-g451-clock
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_force_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_force_clock_%j.err
# Read-only preparation first. A separate allocation replays one step.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g451_force_clock_1900059
src=$base/runs/g451_extend_l_1804770
old=$base/runs/g451_step621_l_1804836
pair=$base/analysis/g451_pair_update_1899844
rev=$1
model=l
checkpoint=3
step=572
src_marker='G451_EXTENDED_VERIFIED l'
pair_marker='G451_PAIR_VERIFIED extend'
source_hash=5c2670baf65b6bb1b55685ed5bfd46622b6cc91100ddc68adafaae4f9f4ed632
summary_hash=bcb58a624d4dab4ea578948c44dd44c87c3a7608558a712b92e44e7f07792ba1
pair_hash=4fa62b68508aae16f54e921ff0cc1b9dad6ee3e076da70fe59719c5378ed96bb
measurements_hash=46fbaab9b8312ed6f9b159fddb452e0feaa463e278a31cba7b4f4874380c0e7b
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_force_clock.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ $2 == stage ]];then
    ranks=${3:-8}
    potential=()
    if [[ $# -ge 4 ]];then
        [[ $ranks == 8 && $4 =~ ^[1-9][0-9]+$ && $# -le 5 ]]
        build=$base/builds/g451_force_clock_$4
        grep -Fxq "$rev" "$build/revision.txt"
        potential=(--potential)
        if [[ $# == 5 ]];then
            [[ $5 == z49 ]]
            src=$old
            pair=$base/analysis/g451_pair_update_1890162
            checkpoint=4
            step=772
            src_marker='G451_STEP621_VERIFIED l'
            pair_marker='G451_PAIR_VERIFIED step621'
            source_hash=23fb855b91261952fee095488c8588e99223c76c82c910fc3c62ab7b1d974b1b
            summary_hash=9a466b9574074e4afaab59a0f216d8ddf7c691f7223923750be387ce425c85f0
            pair_hash=9d028acfb360dbcea9b0b2754dcb0044044c59dc94f8a71f34d638fce1bc6874
            measurements_hash=d8239a7058deee93b5e74f47ae6826662065c0c215b92cdef99fbc03f6978dd3
            potential+=(--summary "$src/summary.json" --ranks 8)
        fi
    fi
    printf -v snapshot 'output_%05d' "$checkpoint"
    printf -v data_file 'data_%05d.h5' "$checkpoint"
    next_step=$((step+1))
    [[ $SLURM_NTASKS == 1 && ( $ranks == 8 || $ranks == 32 ) ]]
    out=$base/runs/g451_force_clock_$SLURM_JOB_ID
    mkdir "$out";cd "$out"
    trap 'echo "$LINENO" >STAGE_FAILED' ERR
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    if ((${#potential[@]} > 0));then
        sha256sum "$build/artifacts.sha256" "$build/source/bin/ramses_final3d" >parents.sha256
    else
        cat >parents.sha256 <<EOF
382724e5cb60d378efcabbf21cb6296c9141d8aeef0b5030b1a95e35213ce9cd  $build/artifacts.sha256
26cb894d395cb1c9f9d7f7ef2cb1c4c3f3b1f6ba2afef79c7af82d3631efb7f8  $build/source/bin/ramses_final3d
EOF
    fi
    cat >>parents.sha256 <<EOF
$source_hash  $src/checkpoint.sha256
$summary_hash  $src/summary.json
bb35a4fcf7642dbccf8611a8fd1d33ee6951ccd23be3299bcfc0144b391ac911  $old/effective.nml
ee40ee1e2b8866d4f07de3b20d2a7d65e8fcdd3a06bc74cc642ff1aba24ae336  $old/inputs.sha256
$pair_hash  $pair/artifacts.sha256
$measurements_hash  $pair/measurements.json
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$build";grep -Fxq G451_FORCE_CLOCK_BUILT COMPLETE
     sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 unchanged.sha256)
    cmp "$build/g451_force_clock.f90" <(show g451_force_clock.f90)
    (cd "$old";sha256sum --strict --status -c inputs.sha256)
    (cd "$src";grep -Fxq "$src_marker" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    (cd "$pair";grep -Fxq "$pair_marker" COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    cmp "$old/zoom_hydro_runtime.sh" <(show zoom_hydro_runtime.sh)
    for name in ic{8..12} ssp;do ln -s "$old/$name" .;done
    ln -s "$src/$snapshot" .
    cp "$build/source/bin/ramses_final3d" .
    cp "$old/zoom_hydro_runtime.sh" .
    cp "$pair/measurements.json" .
    for tool in g451_force_points rar_zoom_ring_forces rar_zoom_gas_rotation ramses_snapshot_units \
                ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49;do show "$tool.py" >"$tool.py";done
    /home/kjhan/miniconda3/bin/python -sB g451_force_points.py "$src/$snapshot/$data_file" "${potential[@]}"
    if ((${#potential[@]} > 0));then
        for tool in g451_force_clock_check g451_potential_clock;do show "$tool.py" >"$tool.py";done
    fi
    sed -e "s/nstepmax=1084$/nstepmax=$next_step/" -e "s/nrestart=3$/nrestart=$checkpoint/" \
        -e 's/aout=0.020007157295233967$/aout=1.1/' "$old/effective.nml" >effective.nml
    grid=5000000; part=32000000
    if [[ $ranks == 32 ]];then
        grid=0; part=0
        checked=$base/runs/g451_force_clock_1900095
        (cd "$checked";grep -Fxq G451_FORCE_CLOCK_MEASURED COMPLETE
         grep -Fxq 1900109 claimed/jobid
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256 parents.sha256 logs.sha256 samples.sha256)
        for name in geometry.json clock_cells.txt checkpoint_sample.npy ramses_final3d zoom_hydro_runtime.sh;do
            cmp "$name" "$checked/$name"
        done
        sha256sum "$checked"/{artifacts.sha256,inputs.sha256} >>parents.sha256
        sed -e 's/ngridmax=5000000$/ngridmax=0/' -e 's/npartmax=32000000$/npartmax=0/' \
            "$checked/effective.nml" >effective.nml
        cmp effective.nml <(sed -e 's/nstepmax=576$/nstepmax=573/' -e 's/foutput=576$/foutput=1000000000/' \
            "$base/runs/g451_l4_32_hpkSmkAy/effective.nml")
    fi
    echo "$ranks" >layout.txt
    printf '%s %s\n' "$src" "$snapshot" >checkpoint-source.txt
    for key in nstepmax="$next_step" nrestart="$checkpoint" noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        use_fftw=.true. levelmin=8 levelmax=20 ngridtot=40000000 nparttot=256000000 nsubcycle=13*1 \
        ngridmax=$grid npartmax=$part hydro=.true. pic=.true. use_mond=.false. cosmo=.true. \
        poisson=.true. metal=.true. cooling=.true. sink=.true. sink_AGN=.true. smbh=.true. \
        agn=.true. eps_star=0.01 haardt_madau=.true. rt=.false. dust_mass_enabled=.false. \
        maxiter_fine=100 abort_on_mg_nonconvergence=.true.; do
        test "$(sed 's/^[[:space:]]*//' effective.nml|grep -Fxc "$key")" = 1
    done
    cat >policy.txt <<EOF
G451 LCDM, 8 to $ranks ranks, step $step to $next_step. One diagnostic update from $src/$snapshot.
Effective file $out/effective.nml
noutput=1 dummy aout=1.1 tout=1e100 foutput=fbackup=1000000000.
No dumps or backups, zero new snapshot bytes.
Allow 1 GiB total for the copied binary, logs and query tables. Free $free bytes.
EOF
    cat policy.txt
    sha256sum job.sbatch revision.txt layout.txt checkpoint-source.txt parents.sha256 effective.nml policy.txt ramses_final3d zoom_hydro_runtime.sh \
        *.py geometry.json measurements.json clock_cells.txt checkpoint_sample.npy ssp/* >inputs.sha256
    if ((${#potential[@]} > 0));then sha256sum checkpoint_phi.npy >>inputs.sha256;fi
    echo G451_FORCE_CLOCK_STAGED >STAGED
    exit 0
fi
[[ $2 == replay && $3 =~ ^[1-9][0-9]+$ ]]
out=$base/runs/g451_force_clock_$3
cd "$out"
ranks=$(cat layout.txt)
case $ranks in
    8) memory=16384; preserve=1 ;;
    32) memory=8192; preserve=0 ;;
    *) exit 2 ;;
esac
[[ $SLURM_NTASKS == "$ranks" && $SLURM_MEM_PER_CPU == "$memory" ]]
grep -Fxq G451_FORCE_CLOCK_STAGED STAGED
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
read -r src snapshot <checkpoint-source.txt
case "$src/$snapshot" in
    "$base/runs/g451_extend_l_1804770/output_00003"|"$base/runs/g451_step621_l_1804836/output_00004") ;;
    *) exit 2 ;;
esac
test "$snapshot" -ef "$src/$snapshot"
(cd "$src";sha256sum --strict --status -c checkpoint.sha256)
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=$preserve
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
cat policy.txt
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*);backups=(backup_*);logs=(rank_*.log);samples=(clock_[0-9]*.txt)
[[ ${dumps[*]} == "$snapshot" && ${#backups[@]} == 0 && ${#logs[@]} == "$ranks" && ${#samples[@]} == "$ranks" ]]
if [[ $ranks == 32 ]];then
    grep -Eq 'RAR_LCDM_REPARTITION_V1 +8 +32 *$' rank_0.log
    grep -Fq 'Particle redistribution done.' rank_0.log
    grep -Fq 'Variable-ncpu restart block done, entering time step' rank_0.log
else
    grep -Fq 'HDF5: streaming restore with saved Hilbert ownership' rank_0.log
fi
for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' \
    'STELLAR_SOURCE_RESTART_IDENTITY_PASS';do
    grep -Fq "$marker" rank_0.log
done
test "$(grep -c 'Time elapsed since last coarse step:' rank_0.log)" = 1
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
sha256sum clock_[0-9]*.txt >samples.sha256
sha256sum rank_*.log launcher.log >logs.sha256
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt layout.txt checkpoint-source.txt parents.sha256 inputs.sha256 effective.nml policy.txt claimed/jobid \
    runtime.txt clock_cells.txt geometry.json samples.sha256 logs.sha256 >artifacts.sha256
if [[ -f checkpoint_phi.npy ]];then
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE \
        /home/kjhan/miniconda3/bin/python -sB g451_potential_clock.py "$ranks" >potential.json
    sha256sum potential.json >>artifacts.sha256
fi
echo G451_FORCE_CLOCK_MEASURED >COMPLETE
