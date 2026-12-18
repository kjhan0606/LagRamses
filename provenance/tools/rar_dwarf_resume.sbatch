#!/bin/bash
#SBATCH --job-name=rar-dwarf-z0-resume
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=24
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
test "${SLURM_NTASKS:?}" = 24
original=$base/runs/dwarf_z0_1756863
gate=$base/runs/dwarf_route_gate_$gate_id
test "$gate_id" = 1774122
audit=$base/analysis/dwarf_route_audit_1774138
(cd "$audit"; grep -Fxq DMO_ROUTE_INVENTORY_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cmp "$audit/routing.txt" <(grep '^RAR_DMO_ROUTING ' "$gate/run.log")
cmp "$audit/checkpoint.json" "$gate/checkpoint.json"
(cd "$gate"; grep -Fxq DWARF_DMO_RESTART_GATE_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256; grep -Fxq "$original" parent_path.txt)
# This segment is designed for the original 32-rank input.
test "$parent_job" = 1756863
parent=$original
state=$(sacct -X -nP -j "$parent_job" -o JobID,State | awk -F'|' -v id="$parent_job" '$1==id {print $2}')
case "$state" in TIMEOUT) ;; *) echo "Unexpected parent state $state"; exit 1;; esac
# Only the verified terminal Slurm diagnostic for this fixed parent is benign.
check_parent_log() {
    awk -v timeout='slurmstepd-grammar111: error: *** STEP 1756863.0 ON grammar111 CANCELLED AT 2026-12-18T13:20:55 DUE TO TIME LIMIT ***' '
        $0 == timeout {seen++; next}
        tolower($0) ~ /error:|fatal:|failed to converge|nan\/inf detected|segmentation fault|mpi_abort/ {bad=1}
        END {exit (seen != 1 || bad)}
    ' "$1"
}
check_parent_log "$parent/run.log"
grep -Fq 'HDF5: full periodic Hilbert extent' "$gate/run.log"
grep -Eq 'Level= +9 FFT direct solve DONE' "$gate/run.log"
grep -Fq 'IC/namelist omega_b consistent:' "$parent/run.log"
if grep -iq 'MPI_ABORT' "$parent/run.log"; then
    echo 'Parent MPI error requires review'; exit 1
fi
grep -Eq "Working with nproc = +24 " "$gate/run.log"
(cd "$original"; sha256sum --strict --status -c inputs.sha256)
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
test -n "$checkpoint" && test "$checkpoint" = "$(cat "$gate/checkpoint_number.txt")"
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
cp "$gate/ramses_final3d" .
cmp ramses_final3d "$base/builds/dwarf_route_build_1774119/ramses_final3d"
cp "$gate/build_revision.txt" build_revision.txt
echo 'e8a3eec8fc0b9823e6f7462a627866438623ee47b664268382c793a9f38e5b8b  ramses_final3d' | (cd "$original"; sha256sum -c --status)
cp "$original/revisions.txt" physics_revisions.txt
ln -s "$original/ic" ic
ln -s "$parent/output_$checkpoint" "output_$checkpoint"
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_checkpoint.py" > validate.py
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
# Check the latest complete checkpoint, including the full 512^3 ID inventory.
env -u LD_LIBRARY_PATH "$py" -B validate.py "$file" > checkpoint.json
cmp checkpoint.json "$gate/checkpoint.json"
number=$((10#$checkpoint))
sed -e 's/^  ngridmax=2000000$/  ngridmax=3200000/' -e 's/^  ngridtot=64000000$/  ngridtot=76800000/' \
    -e 's/^  npartmax=6000000$/  npartmax=8000000/' -e "s/^  nrestart=0$/  nrestart=$number/" -e '/^  outformat=/a\  informat="hdf5"' "$original/effective.nml" > effective.nml
cmp effective.nml <(sed -e 's/^  nstepmax=.*$/  nstepmax=10000/' -e 's/^  aout=1.1$/  aout=1.0/' "$gate/effective.nml")
for line in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. levelmin=9 levelmax=11 \
    "nrestart=$number" nstepmax=10000 noutput=1 aout=1.0 match_aout=.true. tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    ngridmax=3200000 ngridtot=76800000 npartmax=8000000 nparttot=192000000 nremap=10 "nsubcycle=1,10*2" "m_refine=11*8." maxiter_fine=100 \
    abort_on_mg_nonconvergence=.true. ngridmax_auto=.true. npartmax_auto=.true.; do grep -Fxq "  $line" effective.nml; done
printf '%s\n' "Continue the original one-fluid LCDM parent from verified checkpoint $file to redshift zero." \
    "effective_namelist=$root/effective.nml noutput=1 aout=1.0 z=0 tout=1e100 foutput=fbackup=1e9" \
    'Slurm sends the nonterminating USR1 output signal one hour before its time limit. It supplies one recoverable checkpoint if the endpoint has not been reached.' \
    "Each snapshot estimated 25.9 to 35 GB, maximum two new snapshots, combined budget_bytes=$budget free_bytes=$free." > output_policy.txt
cat output_policy.txt
sha256sum build_revision.txt job.sbatch revision.txt parent_path.txt checkpoint_number.txt physics_revisions.txt ramses_final3d effective.nml validate.py checkpoint.json output_policy.txt "$file" "$info" "$gate/artifacts.sha256" "$audit/artifacts.sha256" > inputs.sha256
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
srun --mpi=pmi2 --ntasks=24 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'HDF5: full periodic Hilbert extent' 'VARCPU balance:' 'HDF5 restore AMR' 'HDF5 restore particles' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|segmentation fault|MPI_ABORT' run.log; then exit 1; fi
env -u LD_LIBRARY_PATH "$py" -B - "$gate/gate.json" <<'PYLOG'
import re,math,sys,json
log=open("run.log").read()
gate=json.load(open(sys.argv[1]))
routed=[s.split() for s in log.splitlines() if s.startswith("RAR_DMO_ROUTING ")]
assert len(routed)==len(gate["routing"])==2
for row,ref in zip(routed,gate["routing"]):
    assert row[:4]==ref[:4] and len(row)==6
    assert all(math.isclose(float(x),float(y),rel_tol=1e-10) for x,y in zip(row[4:],ref[4:]))
steps=re.findall(r"Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+).*?epot=\s*(\S+) ekin=\s*(\S+)",log)
assert steps
nums=[int(row[0]) for row in steps]
assert nums==list(range(nums[0],nums[-1]+1)) and nums[0] in [gate['checkpoint_step'],gate['checkpoint_step']+1]
assert all(abs(float(m))<1e-8 and all(math.isfinite(float(x)) for x in (m,e,p,k)) for _,m,e,p,k in steps)
first=steps[nums.index(gate["checkpoint_step"]+1)]
assert all(math.isclose(float(x),y,rel_tol=.01) for x,y in zip(first[-2:],gate["reference_energy"]))
PYLOG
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
env -u LD_LIBRARY_PATH "$py" -B validate.py "$final_file" --ranks 24 > final.json
"$py" -c 'import json; assert abs(json.load(open("final.json"))["aexp"]-1)<1e-8'
printf '%s\n' "$root/$final_file" > final_snapshot_path.txt
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log final.json final_snapshot_path.txt "$final_file" > artifacts.sha256
echo DWARF_Z0_RESUME_VERIFIED > COMPLETE
