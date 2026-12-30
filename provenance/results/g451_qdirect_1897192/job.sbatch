#!/bin/bash
#SBATCH --job-name=rar-g451-qdirect64
#SBATCH --ntasks=64
#SBATCH --mem-per-cpu=8G
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=00:35:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qdirect_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qdirect_%j.err
# Read the original 16-rank file on 64 ranks without changing its contents.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
n=64
mem=8192
build=$base/builds/g451_qdirect_reader_1897171
model=q
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_qdirect.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/g451_step621_q_1804835
restart=$src
control16=$base/runs/g451_wide_16_qBjPKOru
control64=$base/runs/g451_wide_64_1owtqnLX
grep -Fxq 'G451_STEP621_VERIFIED q' "$src/COMPLETE"
cmp "$src/zoom_hydro_runtime.sh" <(show zoom_hydro_runtime.sh)
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
if [[ $2 == stage ]];then
    out=$(mktemp -d "$base/runs/g451_qdirect64_XXXXXXXX")
    cd "$out"
    show g451_qdirect.sbatch >job.sbatch
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $src/artifacts.sha256
bbe8d8c153e4edaf4a5fcfe3be9280853e1c99394144bd76c417a4032271fee2  $src/checkpoint.sha256
4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  $src/ramses_final3d
e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $build/artifacts.sha256
7629f6a543992c3241f2523633a11d1391a3b5e2ee46a1b626190f09a1c87fe9  $control16/measurement.json
ef8100f994e3e40e747b87cdb6268c32256e33b2c58d340dc4f4706a31c7978d  $control64/measurement.json
EOF
    sha256sum --strict --status -c parents.sha256
    (cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    (cd "$build";grep -Fxq G451_QDIRECT_BUILT COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 binary.sha256)
    cp "$build/source/bin/ramses_final3d" .
    cp "$control16/measurement.json" control16.json
    cp "$control64/measurement.json" control64.json
    for dir in ic{8..12} ssp;do ln -s "$src/$dir" .;done
    ln -s "$restart/output_00004" .
    ln -s "$src/rank_0.log" historical.log
    cp "$src"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,zoom_hydro_runtime.sh} .
    for key in zoom_resume.py g451_wide.py g451_qdirect.py; do show "$key" >"$key";done
    cp "$control16/effective.nml" .
    cmp effective.nml "$control64/effective.nml"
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
    sha256sum job.sbatch revision.txt parents.sha256 policy.txt control*.json *.py *.sh effective.nml ramses_final3d historical.log ssp/* >inputs.sha256
    cat policy.txt
    echo "$out"
    exit 0
fi
out=$2
[[ $out == "$base"/runs/g451_qdirect64_???????? && $SLURM_NTASKS == "$n" && $SLURM_MEM_PER_CPU == "$mem" ]]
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
export RAR_HDF5_PRESERVE_HILBERT=0 RAR_RETURN_AUDIT_FROM=621
env |grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
srun --mpi=pmi2 --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1 \
     --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*);backups=(backup_*);logs=(rank_*.log)
[[ ${dumps[*]} == output_00004 && ${#backups[@]} == 0 && ${#logs[@]} == "$n" ]]
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log;then exit 1;fi
sha256sum rank_*.log launcher.log >logs.sha256
for marker in 'FFTW3 CPU direct Poisson solver enabled' 'HDF5 AMR restore done.' 'HDF5 hydro restore done.' 'HDF5 poisson restore done.';do
    grep -Fq "$marker" rank_0.log
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB g451_qdirect.py
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256
(cd "$restart";sha256sum --strict --status -c checkpoint.sha256)
sha256sum job.sbatch revision.txt claimed/jobid effective.nml policy.txt runtime.txt measurement.json comparison.json inputs.sha256 parents.sha256 logs.sha256 >artifacts.sha256
echo "G451_QDIRECT_VERIFIED_$n" >COMPLETE
