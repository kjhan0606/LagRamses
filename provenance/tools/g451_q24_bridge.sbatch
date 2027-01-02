#!/bin/bash
#SBATCH --partition=normal,normal1,normal2
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q24_bridge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q24_bridge_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
first=$base/runs/g451_z29_q_1913546
prior=$base/runs/g451_z24_q_1927799
rev=$1 mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_q24_bridge.sbatch)
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$@"; }
case "$mode" in
 audit)
    [[ $# == 2 && $SLURM_NTASKS == 1 ]]
    out=$base/analysis/g451_q24_bridge_$SLURM_JOB_ID ;;
 continue)
    [[ $# == 3 && $3 =~ ^[1-9][0-9]*$ && $SLURM_NTASKS == 64 && $SLURM_MEM_PER_CPU == 6144 ]]
    audit=$base/analysis/g451_q24_bridge_$3
    (cd "$audit"; grep -Fxq G451_Q24_BRIDGE_CHECKED COMPLETE
     grep -Fxq "$rev" revision.txt; sha256sum --strict --status -c artifacts.sha256 bridge.sha256)
    sacct -XPn -j 1927799 -o JobIDRaw,State |grep -Fxq '1927799|TIMEOUT'
    [[ ! -e $prior/output_00008 && ! -e $prior/COMPLETE ]]
    out=$base/runs/g451_z24_q_$SLURM_JOB_ID ;;
 *) exit 2 ;;
esac
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$first";grep -Fxq 'G451_Z29_VERIFIED q' COMPLETE;sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
(cd "$prior"
 echo '2375d626473f23eb961e3b01e1d14951a7550b8c6637ec6ebe69a0afe217e4dc  inputs.sha256' |sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256
 grep -Fxq 00007 output_00007/COMPLETE
 grep -Eq 'Job control: extra output requested at step +1055' rank_0.log
 grep -Eq 'Fine step= +1056 ' rank_0.log
 logs=(rank_*.log);test "${#logs[@]}" = 64
 if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}";then exit 1;fi)
sha256sum "$prior"/{inputs.sha256,effective.nml,jobcontrol.txt,policy.json} \
    "$prior"/output_00007/{COMPLETE,header_00007.txt,info_00007.txt,data_00007.h5} >bridge.sha256
for f in g451_q24_bridge g451_population g451_writer g451_live_header g451_rank_epoch zoom_epoch zoom_resume peak_qpp_p3_epoch;do
    show "$f.py" >"$f.py"
done
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,ramses_final3d,zoom_hydro_runtime.sh} .
mkdir output_00007
for file in COMPLETE info_00007.txt data_00007.h5;do ln -s "$prior/output_00007/$file" output_00007/;done
for dir in ic{8..12} ssp;do ln -s "$prior/$dir" .;done
py g451_q24_bridge.py stage >stage.log
sha256sum job.sbatch revision.txt effective.nml ramses_final3d *.json *.py zoom_hydro_runtime.sh ssp/* \
    "$first"/{checkpoint,artifacts}.sha256 bridge.sha256 >inputs.sha256
if [[ $mode == audit ]];then
    sha256sum --strict --status -c inputs.sha256 bridge.sha256
    sha256sum job.sbatch revision.txt effective.nml policy.json mid_*.json bridge.sha256 inputs.sha256 stage.log >artifacts.sha256
    echo G451_Q24_BRIDGE_CHECKED >COMPLETE
    exit 0
fi
cmp bridge.sha256 "$audit/bridge.sha256"
cmp effective.nml "$audit/effective.nml"
cmp mid_summary.json "$audit/mid_summary.json"
cmp mid_log.json "$audit/mid_log.json"
model=q
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
logs=(rank_*.log); outputs=(output_[0-9]*); backups=(backup_*)
[[ ${#logs[@]} == 64 && ${outputs[*]} == 'output_00007 output_00008' && ${#backups[@]} == 0 ]]
grep -Fq 'Run completed' rank_0.log
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}";then exit 1;fi
py g451_q24_bridge.py finish
test ! -e smbh_capture_ledger_v1.jsonl
sha256sum --strict --status -c inputs.sha256 bridge.sha256
sha256sum rank_*.log >logs.sha256
sha256sum output_00008/{COMPLETE,data_00008.h5,info_00008.txt} >checkpoint.sha256
sha256sum job.sbatch revision.txt inputs.sha256 policy.json overlap.json summary.json logs.sha256 checkpoint.sha256 \
    population.json output_00008/header_00008.txt bridge.sha256 mid_*.json >artifacts.sha256
echo 'G451_Z24_VERIFIED q' >COMPLETE
