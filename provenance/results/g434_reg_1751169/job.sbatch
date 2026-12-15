#!/bin/bash
#SBATCH --job-name=rar-g434-reg
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_reg_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_reg_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
test "$#" = 1
revision=$1
[[ $revision =~ ^[0-9a-f]{40}$ ]]
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/lcdm_g434_registration.sbatch")
grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE "$ic/COMPLETE"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 67108864
root=$base/analysis/g434_reg_$SLURM_JOB_ID
mkdir "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cd "$root"
cp "$0" job.sbatch
echo "$revision" > revision.txt
echo "Registration only. No RAMSES, snapshots or backups. free_bytes=$free" > output_policy.txt
archive=provenance/results/lcdm_g434_enclosing_z99_1746560
git -C "$repo" archive "$revision" provenance/tools/lcdm_g434_{registration.sh,registration.py,mode_pairs.py} \
    "$archive"/reader_1746923/selected_inputs.sha256 "$archive"/measured/geometry_z99.json | tar -x
tools=$root/provenance/tools
bash "$tools/lcdm_g434_registration.sh" "$base" "$ic" "$archive"
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/* dmo.sha256 \
    registration.sha256 registration.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G434_REGISTRATION_COMPLETE > COMPLETE
