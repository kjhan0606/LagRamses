#!/bin/bash
#SBATCH --job-name=rar-g451-fft-pair
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=02:15:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_fft_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_fft_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
prior=$base/runs/g451_extend_q_1804769
build=$base/builds/g451_fft_check_1895905
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_fft_pair.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test -e "$build/COMPLETE"
test ! -e "$build/FAILED"
grep -Fxq G451_FFT_CHECK_VERIFIED "$build/COMPLETE"
grep -Fxq 828d85c34e75daad15870b2d861f98ee03451be8 "$build/revision.txt"
cmp "$build/qumond_composite.f90" <(git -C "$repo" show "$rev:patch/lagRamses/qumond_composite.f90")
grep -Fxq 'G451_EXTENDED_VERIFIED q' "$prior/COMPLETE"
test ! -e "$prior/FAILED"
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt 4294967296
if [[ $2 == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_fft_pair_XXXXXXXX")
    cd "$root"
    echo "$rev" >revision.txt
    show g451_fft_pair.sbatch >job.sbatch
    for f in g451_regrid.py g451_fft_pair.py zoom_resume.py zoom_hydro_runtime.sh;do show "$f" >"$f";done
    cp "$prior"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
    git -C "$repo" show "$rev:provenance/results/g451_region_history_1860287/parent_cells.csv.gz" >parent_cells.csv.gz
    cat >parents.sha256 <<EOF
e9a43e9f929825374156f75a435a5a870b18f934f8e197f7ffdeeb136e067433  $prior/artifacts.sha256
7f10f71d06ae1384059b60abf6040cf614aca74aa666f70279e2e33d969ee795  $prior/checkpoint.sha256
45dc8c8d14042da0ada1b59df6270fb611272e05e0366c55fda46b45e50c9214  $prior/effective.nml
4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  $prior/ramses_final3d
43aef92fa8ed5762d7cc09f83205a1dff434eb55b15e6bd79158bf9ba92d2166  $build/artifacts.sha256
a553e0aaa1aa941f22dfe72fce35802f507f939faaf95f0294f8ee93bc877753  $build/ramses_final3d
EOF
    sha256sum --strict --status -c parents.sha256
    cmp zoom_hydro_runtime.sh "$prior/zoom_hydro_runtime.sh"
    (cd "$build"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$build/ramses_final3d" .
    test "$(stat -Lc %s "$prior/output_00003/data_00003.h5")" = 10852315008
    cat >policy.txt <<EOF
G451, short QUMOND hydrodynamic restart from step 480 at z=58.832. Two runs of four updates on the same 16 ranks, 20 GiB per CPU.
Input $prior/output_00003/data_00003.h5 (10852315008 bytes linked). Binary from Grammar 1895905.
Only RAR_QUMOND_SPARSE_FFT changes. Both runs use the same FFT, force sampling and GMRES timing.
Each has noutput=1, aout=1.1 and tout=1e100 (unreachable), foutput=fbackup=1000000000.
No scheduled redshifts, snapshots or backups. Zero new dump bytes. 4 GiB for working files, $free bytes free.
EOF
    for arm in reference sparse;do
        mkdir -p "$arm/output_00003"
        for link in ssp ic{8..12} output_00003/{COMPLETE,data_00003.h5,info_00003.txt};do
            test -e "$prior/$link"
            ln -s "$prior/$link" "$arm/$link"
        done
        sed 's/^ nrestart=2$/ nrestart=3/;s/^ nstepmax=481$/ nstepmax=484/;s/^ foutput=480$/ foutput=1000000000/' \
            "$prior/effective.nml" >"$arm/effective.nml"
        cmp "$arm/effective.nml" <(git -C "$repo" show "$rev:provenance/results/g451_scale_check_1895780/q/effective.nml")
        for setting in nrestart=3 nstepmax=484 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
            levelmin=8 levelmax=20 ngridtot=40000000 nparttot=4194304 nsubcycle=13*1 nremap=0 \
            omega_b=0.0493017 omega_m=0.0493017 cosmo=.true. hydro=.true. poisson=.true. pic=.true. \
            use_mond=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. maxiter_fine=100 \
            rar_birth_level=20 rar_composite_birth=.true. rar_early_gas_refine=.true. m_refine=32768.,4096.,512.,64.,9*8. \
            gamma=1.6666666666666667 "riemann='hllc'" pressure_fix=.false. courant_factor=0.4 \
            sink=.true. sink_AGN=.true. bondi=.true. create_sinks=.true. smbh=.true. agn=.true. \
            eps_star=0.01 cooling=.true. haardt_madau=.true. metal=.true. rt=.false. "radiation_transport='none'" dust_mass_enabled=.false.;do
            grep -Fxq "$setting" <(sed 's/^ *//' "$arm/effective.nml") || { echo "Missing $setting";exit 1; }
        done
        grep -Fq "feedback_mode='channel_resolved'" "$arm/effective.nml"
        grep -Fq 'use_snii=.true.' "$arm/effective.nml"
        echo "Effective namelist $root/$arm/effective.nml" >>policy.txt
    done
    sha256sum revision.txt job.sbatch policy.txt parents.sha256 ramses_final3d parent_cells.csv.gz *.py \
        zoom_hydro_runtime.sh {reference,sparse}/effective.nml reference/ssp/* >inputs.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
root=$2
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g451_fft_pair_[A-Za-z0-9]{8}$ ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
test "$SLURM_NTASKS" = 16
test "$SLURM_MEM_PER_CPU" = 20480
test "$SLURM_CPUS_PER_TASK" = 1
mkdir claimed
trap 'echo "$LINENO" >"$root/FAILED"' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$prior"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256 logs.sha256 inputs.sha256)
(cd "$build"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp ramses_final3d "$build/ramses_final3d"
cat policy.txt
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
scontrol show hostnames "$SLURM_JOB_NODELIST" >hosts.txt
for arm in reference sparse;do
  (
    cd "$arm"
    out=$PWD
    model=q
    for link in ssp ic{8..12} output_00003/{COMPLETE,info_00003.txt,data_00003.h5};do
        test -L "$link"
        test "$link" -ef "$prior/$link"
    done
    source ../zoom_hydro_runtime.sh
    export RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_GUESS_SAMPLE=1 RAR_QUMOND_GMRES_PROFILE=1
    export RAR_QUMOND_SPARSE_FFT=0
    if [[ $arm == sparse ]];then export RAR_QUMOND_SPARSE_FFT=1;fi
    ldd ../ramses_final3d >libraries.txt
    if grep -Fq 'not found' libraries.txt;then exit 1;fi
    env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
    TIMEFORMAT='%3R'
    { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log "$root/ramses_final3d" effective.nml </dev/null; } >launcher.log 2>timing.txt
    shopt -s nullglob
    outputs=(output_*); backups=(backup_*); logs=(rank_*.log)
    test "${outputs[*]}" = output_00003
    test "${#backups[@]}" = 0
    test "${#logs[@]}" = 16
    grep -Fq 'Run completed' rank_0.log
    grep -Fq 'RAR_QUMOND_FFT_PRECOND_V1' rank_0.log
    grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
    for log in "${logs[@]}";do
        if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]' "$log";then
            echo "Failed diagnostics in $arm/$log";exit 1
        fi
    done
    py ../zoom_resume.py compare q "$prior" output_00003/data_00003.h5 >overlap.json
    sha256sum rank_*.log launcher.log runtime.txt libraries.txt timing.txt overlap.json >logs.sha256
  )
done
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$prior";sha256sum --strict --status -c checkpoint.sha256)
py g451_fft_pair.py compare
sha256sum revision.txt job.sbatch claimed/jobid hosts.txt parents.sha256 inputs.sha256 policy.txt comparison.json \
    {reference,sparse}/{effective.nml,runtime.txt,timing.txt,libraries.txt,logs.sha256,overlap.json} >artifacts.sha256
echo G451_FFT_PAIR_VERIFIED >COMPLETE
