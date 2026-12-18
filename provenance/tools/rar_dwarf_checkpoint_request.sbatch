#!/bin/bash
#SBATCH --job-name=rar-dwarf-checkpoint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_checkpoint_request_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_checkpoint_request_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full runner revision}
job=${2:?original DMO parent job}
[[ "$job" == 1756863 ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_checkpoint_request.sbatch")
root=$base/runs/dwarf_z0_$job
# The job may have already ended or saved the later checkpoint. Do not send
# a duplicate signal in either case. The application handler is verified.
if [[ $(squeue -h -j "$job" -o '%T') != RUNNING ]]; then
    echo 'Parent no longer running. No checkpoint requested.'; exit 0
fi
if [[ -e "$root/output_00003" ]]; then
    echo 'A third output already exists. No checkpoint requested.'; exit 0
fi
test -f "$root/output_00002/COMPLETE"
test ! -e "$root/FAILED"
test "$(squeue -h -j "$job" -o "%j")" = rar-dwarf-z0
test -f "$root/output_00001/COMPLETE"
test "$(grep -c "HDF5 output done" "$root/run.log")" = 2
test "$(grep -c "SIGNAL 10: Output will be written" "$root/run.log")" = 4
grep -Fxq "  noutput=1" "$root/effective.nml"
grep -Fxq "  aout=1.0" "$root/effective.nml"
grep -Fxq "  tout=1.0d100" "$root/effective.nml"
grep -Fxq "  foutput=1000000000" "$root/effective.nml"
grep -Fxq "  fbackup=1000000000" "$root/effective.nml"
grep -aFq 'SIGNAL 10: Output will be written to disk during next main step.' "$root/ramses_final3d"
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 103079215104
scancel --signal=USR1 "$job.0"
printf '%s\n' "Nonterminating signal requested on application step $job.0. The output is verified separately after its native COMPLETE marker."
