#!/bin/bash
#SBATCH --job-name=rar-g451-qfield
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qfield_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qfield_%j.err
# Read-only preparation first. A separate allocation replays one step.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g451_qfield_1900313
src=$base/runs/g451_extend_q_1804769
old=$base/runs/g451_step621_q_1804835
pair=$base/analysis/g451_pair_update_1899844
rev=$1
model=q
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_qfield.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ $2 == stage ]];then
    ranks=64
    [[ $SLURM_NTASKS == 1 ]]
    out=$base/runs/g451_qfield_$SLURM_JOB_ID
    mkdir "$out";cd "$out"
    trap 'echo "$LINENO" >STAGE_FAILED' ERR
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
bdabc2c9017dbcc7990b552d75cdf7a658455df0205815c6a3f6a9c6ebaac20b  $build/artifacts.sha256
4dfc817e3f942da3450321a9e6a4f26cc6598a148e2195ae6d2ae2f60b7b99ec  $build/source/bin/ramses_final3d
e9a43e9f929825374156f75a435a5a870b18f934f8e197f7ffdeeb136e067433  $src/artifacts.sha256
7f10f71d06ae1384059b60abf6040cf614aca74aa666f70279e2e33d969ee795  $src/checkpoint.sha256
219e383ba337c1ef9281d56ab8a398951ff34d9ed65072df30a75d3b48a17c56  $old/effective.nml
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $old/artifacts.sha256
1917940ca96e930ba8c43b0a252e21edea6330853d022d7c628850b69ad48e98  $old/inputs.sha256
4fa62b68508aae16f54e921ff0cc1b9dad6ee3e076da70fe59719c5378ed96bb  $pair/artifacts.sha256
46fbaab9b8312ed6f9b159fddb452e0feaa463e278a31cba7b4f4874380c0e7b  $pair/measurements.json
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$build";grep -Fxq G451_QFIELD_BUILT COMPLETE
     sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 unchanged.sha256)
    cmp "$build/g451_qfield.f90" <(show g451_qfield.f90)
    (cd "$old";grep -Fxq 'G451_STEP621_VERIFIED q' COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    (cd "$src";grep -Fxq 'G451_EXTENDED_VERIFIED q' COMPLETE
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    (cd "$pair";grep -Fxq 'G451_PAIR_VERIFIED extend' COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    cmp "$old/zoom_hydro_runtime.sh" <(show zoom_hydro_runtime.sh)
    for name in ic{8..12} ssp;do ln -s "$old/$name" .;done
    ln -s "$src/output_00003" .
    cp "$build/source/bin/ramses_final3d" .
    cp "$old/zoom_hydro_runtime.sh" .
    cp "$pair/measurements.json" .
    for tool in g451_force_points rar_zoom_ring_forces rar_zoom_gas_rotation ramses_snapshot_units \
                ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49;do show "$tool.py" >"$tool.py";done
    /home/kjhan/miniconda3/bin/python -sB g451_force_points.py "$src/output_00003/data_00003.h5" q
    sed -e 's/nstepmax=622$/nstepmax=481/' -e 's/foutput=621$/foutput=1000000000/' "$old/effective.nml" >effective.nml
    cmp effective.nml <(sed -e 's/nrestart=2$/nrestart=3/' -e 's/foutput=480$/foutput=1000000000/' "$src/effective.nml")
    echo "$ranks" >layout.txt
    for key in nstepmax=481 nrestart=3 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        use_fftw=.true. levelmin=8 levelmax=20 ngridtot=40000000 nparttot=4194304 nsubcycle=13*1 \
        hydro=.true. pic=.true. use_mond=.true. cosmo=.true. mond_type=1 mond_mu_type=1 a0_mond=1.2d-8 \
        omega_b=0.0493017 omega_m=0.0493017 g_ext_mond=0.,0.,0. rar_birth_level=20 nremap=0 \
        poisson=.true. metal=.true. cooling=.true. sink=.true. sink_AGN=.true. smbh=.true. \
        agn=.true. eps_star=0.01 haardt_madau=.true. rt=.false. dust_mass_enabled=.false. \
        maxiter_fine=100 abort_on_mg_nonconvergence=.true.; do
        test "$(sed 's/^[[:space:]]*//' effective.nml|grep -Fxc "$key")" = 1
    done
    grep -Fq 'RAR_QUMOND_MPI_FFT=1' zoom_hydro_runtime.sh
    cat >policy.txt <<EOF
G451 QUMOND, 16 to $ranks ranks (4 GiB each), step 480 to 481. One diagnostic update from $src/output_00003.
Read the native Newtonian and QUMOND gradients at the common source epoch before any evolution.
Effective file $out/effective.nml
noutput=1 dummy aout=1.1 tout=1e100 foutput=fbackup=1000000000.
No dumps or backups, zero new snapshot bytes. The full parent dump was 10852315008 bytes.
Reserve 4 GiB for code, logs and samples. Free $free bytes.
EOF
    cat policy.txt
    sha256sum job.sbatch revision.txt layout.txt parents.sha256 effective.nml policy.txt ramses_final3d zoom_hydro_runtime.sh \
        *.py geometry.json measurements.json clock_cells.txt checkpoint_sample.npy ssp/* >inputs.sha256
    echo G451_QFIELD_STAGED >STAGED
    exit 0
fi
[[ $2 == replay && $3 =~ ^[1-9][0-9]+$ ]]
out=$base/runs/g451_qfield_$3
cd "$out"
ranks=$(cat layout.txt)
[[ $ranks == 64 ]]
memory=4096
preserve=0
[[ $SLURM_NTASKS == "$ranks" && $SLURM_MEM_PER_CPU == "$memory" ]]
grep -Fxq G451_QFIELD_STAGED STAGED
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
test output_00003 -ef "$src/output_00003"
(cd "$src";sha256sum --strict --status -c checkpoint.sha256)
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=$preserve
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
cat policy.txt
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*);backups=(backup_*);logs=(rank_*.log);samples=(qfield_cells_*.txt);moments=(qfield_moments_*.txt)
[[ ${dumps[*]} == output_00003 && ${#backups[@]} == 0 && ${#logs[@]} == "$ranks" && ${#samples[@]} == "$ranks" && ${#moments[@]} == "$ranks" ]]
grep -Eq 'RAR_QUMOND_REPARTITION_V1 +16 +64 *$' rank_0.log
grep -Eq 'RAR_QUMOND_RESTART_CLOCK_V1 +480 ' rank_0.log
for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'RAR_QUMOND_FFT_PRECOND_V1' \
    'RAR_QUMOND_EVOLVE_END_V1' 'STELLAR_SOURCE_RESTART_IDENTITY_PASS';do
    grep -Fq "$marker" rank_0.log
done
test "$(grep -c 'Time elapsed since last coarse step:' rank_0.log)" = 1
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
sha256sum qfield_cells_*.txt qfield_moments_*.txt >samples.sha256
sha256sum rank_*.log launcher.log >logs.sha256
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt layout.txt parents.sha256 inputs.sha256 effective.nml policy.txt claimed/jobid \
    runtime.txt clock_cells.txt geometry.json samples.sha256 logs.sha256 >artifacts.sha256
echo G451_QFIELD_MEASURED >COMPLETE
