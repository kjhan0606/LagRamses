#!/bin/bash
#SBATCH --job-name=rar-dwarf-z0-resume
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=384G
#SBATCH --time=2-00:00:00
#SBATCH --signal=USR1@3600
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_z0_resume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_z0_resume_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full runner revision}
parent_job=${2:?terminal parent job}
gate_id=${3:?completed DMO restart preflight}
[[ "$parent_job" =~ ^[0-9]+$ && "$gate_id" =~ ^[0-9]+$ ]]
runner=provenance/tools/rar_dwarf_resume.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
test "${SLURM_NTASKS:?}" = 32
original=$base/runs/dwarf_z0_1756863
gate=$base/runs/dwarf_restart_gate_$gate_id
(cd "$gate"; grep -Fxq DWARF_DMO_RESTART_GATE_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256; grep -Fxq "$original" parent_path.txt)
if [[ "$parent_job" == 1756863 ]]; then parent=$original; else parent=$base/runs/dwarf_z0_resume_$parent_job; fi
# The parent may have hit its time limit. A complete native HDF5 output is
# the recovery receipt; the previous wrapper's exit code is not the receipt.
test -d "$parent"
shopt -s nullglob
checkpoint=''
for output in "$parent"/output_[0-9]*; do
    number=${output##*_}
    if [[ "$number" =~ ^[0-9]{5}$ && -f "$output/COMPLETE" && -s "$output/data_$number.h5" && -s "$output/info_$number.txt" ]]; then
        checkpoint=$number
    fi
done
test -n "$checkpoint"
file=$parent/output_$checkpoint/data_$checkpoint.h5
info=$parent/output_$checkpoint/info_$checkpoint.txt
root=$base/runs/dwarf_z0_resume_${SLURM_JOB_ID:?}
budget=$((80*1024**3)); free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$budget"
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf '%s\n' "$parent" > parent_path.txt
printf '%s\n' "$checkpoint" > checkpoint_number.txt
cp "$original/ramses_final3d" .
echo 'e8a3eec8fc0b9823e6f7462a627866438623ee47b664268382c793a9f38e5b8b  ramses_final3d' | sha256sum -c --status
cp "$original/revisions.txt" physics_revisions.txt
ln -s "$original/ic" ic
ln -s "$parent/output_$checkpoint" "output_$checkpoint"
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_checkpoint.py" > validate.py
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
# Check the latest complete checkpoint, including the full 512^3 ID inventory.
env -u LD_LIBRARY_PATH "$py" -B validate.py "$file" > checkpoint.json
number=$((10#$checkpoint))
sed -e "s/^  nrestart=0$/  nrestart=$number/" -e '/^  outformat=/a\  informat="hdf5"' "$original/effective.nml" > effective.nml
for line in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. levelmin=9 levelmax=11 \
    "nrestart=$number" nstepmax=10000 noutput=1 aout=1.0 match_aout=.true. tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    abort_on_mg_nonconvergence=.true. ngridmax_auto=.true. npartmax_auto=.true.; do grep -Fxq "  $line" effective.nml; done
printf '%s\n' "Continue the original one-fluid LCDM parent from verified checkpoint $file to redshift zero." \
    "effective_namelist=$root/effective.nml noutput=1 aout=1.0 z=0 tout=1e100 foutput=fbackup=1e9" \
    'Slurm sends the nonterminating USR1 output signal one hour before its time limit. It supplies one recoverable checkpoint if the endpoint has not been reached.' \
    "Each snapshot estimated 25.9 to 35 GB, maximum two new snapshots, combined budget_bytes=$budget free_bytes=$free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt parent_path.txt checkpoint_number.txt physics_revisions.txt ramses_final3d effective.nml validate.py checkpoint.json output_policy.txt "$file" "$info" "$gate/artifacts.sha256" > inputs.sha256
# An earlier segment may have reached z=0 after writing an intermediate dump.
# In that case preserve its endpoint and do not evolve a duplicate segment.
if "$py" -c 'import json,sys; sys.exit(0 if abs(json.load(open("checkpoint.json"))["aexp"]-1)<1e-8 else 1)'; then
    cp checkpoint.json final.json
    printf '%s\n' "$file" > final_snapshot_path.txt
    printf '%s\n' 'Existing z=0 endpoint verified; no evolution performed.' > run.log
    sha256sum -c --status inputs.sha256
    sha256sum inputs.sha256 final.json final_snapshot_path.txt run.log > artifacts.sha256
    echo DWARF_Z0_RESUME_VERIFIED > COMPLETE
    exit 0
fi
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
srun --mpi=pmi2 --ntasks=32 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'HDF5 restore AMR' 'HDF5 restore particles' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|segmentation fault|MPI_ABORT' run.log; then exit 1; fi
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#backups[@]}" = 0 && test "${#outputs[@]}" -le 3
last=${outputs[-1]}; final_number=${last##*_}; final_file=$last/data_$final_number.h5
test "$final_number" != "$checkpoint" && test -f "$last/COMPLETE"
written=0
for output in "${outputs[@]}"; do
    [[ -L "$output" ]] && continue
    n=${output##*_}; size=$(stat -c %s "$output/data_$n.h5"); written=$((written+size))
done
test "$written" -lt "$budget"
env -u LD_LIBRARY_PATH "$py" -B validate.py "$final_file" > final.json
"$py" -c 'import json; assert abs(json.load(open("final.json"))["aexp"]-1)<1e-8'
printf '%s\n' "$root/$final_file" > final_snapshot_path.txt
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log final.json final_snapshot_path.txt "$final_file" > artifacts.sha256
echo DWARF_Z0_RESUME_VERIFIED > COMPLETE
