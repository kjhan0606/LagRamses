#!/bin/bash
#SBATCH --job-name=rar-iv-kin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_check_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_check.sbatch)
out=$base/iv_check_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Fixed FIRE-2 particles. No evolution, observations, snapshots or backups." >policy.txt
show tools/iv_check.py >iv_check.py
show tools/g451_contrast.py >g451_contrast.py
show tools/iv_kinematics.py >iv_kinematics.py
ref=$base/rar_fire_donorgas_1797763
cmp "$ref/inputs.sha256" <(show results/rar_fire_donorgas_1797763/inputs.sha256)
grep -Fxq FIRE_DONOR_GAS_VERIFIED "$ref/COMPLETE"
cp "$ref"/{native,reference,stencil}.py .
ln -s "$ref"/m11?.npz .
cp "$base"/iv_field_1894441/source.sha256 .
cmp source.sha256 <(show results/iv_field_1894441/source.sha256)
sha256sum --strict --status -c source.sha256
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl"
for item in 256:1894441:1797315 384:1894444:1797316 512:1894445:1797313; do
    IFS=: read -r n id prior <<<"$item"
    dir=$base/iv_field_$id
    [[ "$(cat "$dir/revision.txt")" = a500b8ba81dc4b6c30323dd5e32db993bfd6e5de ]]
    grep -Fxq IV_FIELD_VERIFIED "$dir/COMPLETE"
    test ! -e "$dir/FAILED"
    cmp "$dir/job.sbatch" <(show tools/iv_field.sbatch)
    (cd "$dir"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    mkdir "$n"
    cp "$dir"/{rings.csv,summary.json,contrasts.json,artifacts.sha256} "$n/"
    show "results/rar_p2_fireenv_$prior/profiles.csv" >"prior$n.csv"
    show "results/rar_p2_fireenv_$prior/artifacts.sha256" | awk -v n="$n" '$2=="profiles.csv"{print $1 "  prior" n ".csv"}' | sha256sum --strict --status -c -
done
sha256sum *.py *.npz source.sha256 job.sbatch revision.txt policy.txt prior*.csv [235]??/* >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB iv_kinematics.py
/home/kjhan/miniconda3/bin/python -sB iv_check.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt inputs.sha256 progress.txt support.csv kinematics.csv response.csv response.png response.pdf >artifacts.sha256
echo IV_CHECK_VERIFIED >COMPLETE
