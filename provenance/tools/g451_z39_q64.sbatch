#!/bin/bash
#SBATCH --job-name=rar-g451-z39-q
#SBATCH --partition=normal
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_q_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_q_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
transport=${2:-hllc_minmod}
[[ $# -le 2 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 64 && $SLURM_MEM_PER_CPU == 6144 ]]
[[ $transport == hllc_minmod || $transport == llf_sonic_minmod ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_z39_q64.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
prior=$base/runs/g451_step621_q_1804835
failed=$base/runs/g451_z39_q_1907888
check=$base/analysis/g451_q4_check_1897349
build=$base/builds/g451_qdirect_reader_1897171
out=$base/runs/g451_z39_q_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cat >parents.sha256 <<EOF
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $prior/artifacts.sha256
bbe8d8c153e4edaf4a5fcfe3be9280853e1c99394144bd76c417a4032271fee2  $prior/checkpoint.sha256
5f3dc4e66281bdc446339825717d1bf624ec876525f31ab91c184964c546942a  $check/artifacts.sha256
e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $build/artifacts.sha256
e7dce78f954588345aa05ca27e2ee66880f829d5bbf6a4e76c95ba21bdb5c890  $failed/effective.nml
EOF
sha256sum --strict --status -c parents.sha256
(cd "$prior";grep -Fxq 'G451_STEP621_VERIFIED q' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256 checkpoint.sha256)
(cd "$check";grep -Fxq G451_Q4_CHECKED_paired COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
(cd "$build";grep -Fxq G451_QDIRECT_BUILT COMPLETE
 sha256sum --strict --status -c artifacts.sha256 binary.sha256)
cp "$check/history64.json" .
cp "$build/source/bin/ramses_final3d" .
echo '7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  ramses_final3d' |
    sha256sum --strict --status -c -
for dir in ic{8..12} ssp;do ln -s "$prior/$dir" .;done
mkdir output_00004
for f in COMPLETE info_00004.txt data_00004.h5;do ln -s "$prior/output_00004/$f" output_00004/;done
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
for f in g451_z39_q64.py g451_rank_epoch.py g451_writer.py zoom_resume.py zoom_epoch.py peak_qpp_p3_epoch.py \
    zoom_rank_replay.py zoom_hydro_runtime.sh;do show "$f" >"$f";done
cmp zoom_hydro_runtime.sh "$prior/zoom_hydro_runtime.sh"
cmp zoom_hydro_runtime.sh "$failed/zoom_hydro_runtime.sh"
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB g451_z39_q64.py "$@"; }
py prepare "$transport"
if [[ $transport == hllc_minmod ]]; then
    cmp effective.nml "$failed/effective.nml"
else
    failed_q64=$base/runs/g451_z39_q_1910061
    grep -Fq 'nonpositive raw evolving gas internal energy' "$failed_q64/rank_14.log"
    diff -U0 "$failed/effective.nml" effective.nml >hydro_transport.diff || test "$?" = 1
fi
sha256sum job.sbatch revision.txt parents.sha256 policy.json *.py *.sh history64.json \
    effective.nml ramses_final3d ssp/* >inputs.sha256
model=q
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=0 RAR_RETURN_AUDIT_FROM=621 RAR_STELLAR_BIRTH_LEDGER=1
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
logs=(rank_*.log); outputs=(output_*); backups=(backup_*)
[[ ${#logs[@]} == 64 && ${outputs[*]} == 'output_00004 output_00005' && ${#backups[@]} == 0 ]]
test ! -L output_00005/data_00005.h5
grep -Fxq 00005 output_00005/COMPLETE
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}";then
    echo 'Rejected numerical diagnostic' >&2
    exit 1
fi
py verify
(cd "$prior";sha256sum --strict --status -c checkpoint.sha256)
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum rank_*.log >logs.sha256
sha256sum output_00005/{COMPLETE,data_00005.h5,info_00005.txt} >checkpoint.sha256
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 policy.json overlap.json summary.json \
    writer.json logs.sha256 checkpoint.sha256 >artifacts.sha256
echo 'G451_Z39_VERIFIED q' >COMPLETE
