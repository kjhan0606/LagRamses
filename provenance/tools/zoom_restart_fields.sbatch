#!/bin/bash
#SBATCH --job-name=rar-zoom-restart-field
#SBATCH --partition=normal
#SBATCH --ntasks=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_restart_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_restart_fields_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
parent=$base/runs/zoom_q_aout_1804892
solver=$base/runs/g451_first_q_1801737/ramses_final3d
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_restart_fields.sbatch")
(cd "$parent" && grep -Fxq QUMOND_MATCHED_AOUT_RESTART_VERIFIED COMPLETE && sha256sum --strict --status -c inputs.sha256 artifacts.sha256 checkpoints.sha256)
out=$base/runs/zoom_restart_fields_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/zoom_restart_fields.py" >compare.py
for obj in ic{3..5} ssp; do ln -s "$parent/$obj" .; done
mkdir continuous
cd continuous
sed -e 's/^ noutput=1$/ noutput=2/' -e 's/^ aout=.020003$/ aout=.020003,.020009/' \
    -e 's/^ tout=1.0d100$/ tout=2*1.0d100/' "$parent/fresh/effective.nml" >effective.nml
for line in noutput=2 'aout=.020003,.020009' 'tout=2*1.0d100' match_aout=.true. foutput=1000000000 fbackup=1000000000; do grep -Fxq " $line" effective.nml; done
avail=$(df -B1 --output=avail . | tail -1)
test "$avail" -gt 1073741824
echo "Dense gas continuous QUMOND control, $out/continuous/effective.nml. noutput=2 at a=.020003,.020009. Each reference dump was 44044728 bytes; allow 128 MiB each. foutput=fbackup=1e9, zero backups. Available bytes $avail." | tee ../policy.txt
sha256sum "$parent"/{runtime.sh,inputs.sha256,checkpoints.sha256,artifacts.sha256} "$solver" effective.nml >inputs.sha256
model=q
source "$parent/runtime.sh"
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.001953125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.001953125 RAR_HDF5_PRESERVE_HILBERT=1
srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$solver" effective.nml </dev/null
shopt -s nullglob
dumps=(output_*); backups=(backup_*)
test "${dumps[*]}" = 'output_00001 output_00002'
test "${#backups[@]}" = 0
grep -q 'Run completed' rank_0.log
if grep -Eiq 'ERROR:|FATAL:|failed to converge|did not converge|MPI_ABORT|NaN/Inf detected' rank_*.log; then exit 1; fi
for idx in 00001 00002; do test -s "output_$idx/COMPLETE"; done
env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB ../compare.py "$parent" >../result.json
sha256sum --strict --status -c inputs.sha256
sha256sum output_*/{COMPLETE,data_*.h5,info_*.txt} >checkpoints.sha256
cd "$out"
sha256sum job.sbatch revision.txt compare.py policy.txt result.json continuous/{effective.nml,inputs.sha256,checkpoints.sha256,rank_*.log} >artifacts.sha256
echo QUMOND_RESTART_FIELDS_MEASURED >COMPLETE
