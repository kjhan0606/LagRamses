#!/bin/bash
#SBATCH --job-name=rar-beamchange
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_beamchange_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_beamchange_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_beamchange.sbatch)
out=$base/rar_fire_beamchange_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Project circular speeds with fixed and varying neutral brightness. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_beamchange.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_donorgas_1797763
use "$d"
grep -Fxq FIRE_DONOR_GAS_VERIFIED "$base/$d/COMPLETE"
cp "$base/$d"/{native,reference,stencil,regular,projection}.py .
cp "$base/$d/rotation.csv" .
show fire_gas_transfer_plan_2026-12-21.md >plan.md
t=$base/rar_fire_tracers_1799436
r=$base/rar_fire_radtransfer_1799386_0
grep -Fxq TRACER_TRANSFER_VERIFIED "$t/COMPLETE"
grep -Fxq 7ec53207a951a475d3ed81fee08cf3f000327cd6 "$t/revision.txt"
grep -Fxq RADIAL_TRANSFER_VERIFIED "$r/COMPLETE"
grep -Fxq 6e1a1d157f763b28ee15f04cef7e70b07afa953f "$r/revision.txt"
for f in "$t" "$r";do (cd "$f";sha256sum --strict --status -c inputs.sha256 artifacts.sha256);done
ln -s "$r/particles.npz" .
cp "$r"/{direction.csv,profiles.csv} .
cp "$t/views.csv" .
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
sha256sum *.py *.csv *.npz *.txt job.sbatch plan.md "$t/artifacts.sha256" "$r/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq BEAM_RESPONSE_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt scan.csv summary.csv parts.csv mean.csv beam.png beam.pdf >artifacts.sha256
echo BEAM_RESPONSE_VERIFIED >COMPLETE
