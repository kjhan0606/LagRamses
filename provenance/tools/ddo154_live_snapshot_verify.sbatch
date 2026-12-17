#!/bin/bash
#SBATCH --job-name=rar-ddo154-snapshot-verify
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --exclude=grammar003
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_snapshot_verify_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_snapshot_verify_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?pinned revision}
parent=$base/runs/ddo154_live_qumond_${2:?native simulation job}
script=provenance/tools/ddo154_live_snapshot_verify.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$script")
(cd "$parent"; grep -Fq 'Run completed' run.log
 if grep -Eiq 'ERROR:|FATAL:|failed to converge|NaN/Inf detected' run.log; then exit 1; fi
 sha256sum --strict --status -c inputs.sha256)
snapshot=$parent/output_00001/data_00001.h5
test -f "$parent/output_00001/COMPLETE"
test "$(stat -c %s "$snapshot")" -lt 8589934592
root=$base/analysis/ddo154_live_snapshot_verify_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$parent"/{seed.json,star_profile_code.dat} .
ln -s "$parent/ic" ic
git -C "$repo" archive "$rev" provenance/tools/{ddo154_live_qumond_seed,analyze_qumond_spherical_reference}.py |tar xf -
sha256sum job.sbatch revision.txt seed.json star_profile_code.dat provenance/tools/*.py "$parent/inputs.sha256" "$parent/run.log" "$parent/output_00001/COMPLETE" "$snapshot" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/ddo154_live_qumond_seed.py verify "$snapshot" --workers "$SLURM_CPUS_PER_TASK"
 /home/kjhan/miniconda3/bin/python -c 'import json; a=json.load(open("verified.json")); assert a["step"]==1 and a["time_myr"]>0'
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 verified.json > artifacts.sha256
echo DDO154_POSTVERIFY_COMPLETE > COMPLETE
