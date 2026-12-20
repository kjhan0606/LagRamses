#!/bin/bash
#SBATCH --job-name=rar-peak-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_match_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_match_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=initial
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_match_ic.sbatch)
out=$base/analysis/peak_match_ic_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only periodic peak matching. Mode $mode. No simulations, snapshots or backups. 1 GiB budget." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_match_ic peak_match9 peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
src=$base/analysis/peak_match9_1798529
(cd "$src"
 grep -Fxq 'PEAK_MATCH_VERIFIED early' COMPLETE
 echo 'b780cab25b0b8d3a407f08d544f93b723d3e90b900d5023cd842dc361bb54bf9  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp peak_match9.py "$src/peak_match9.py"
cmp peak_z9_peaks.py "$src/peak_z9_peaks.py"
cp "$src/controls.npz" early.npz
for b in q l;do ln -s "$(realpath "$src/$b")" "$b";done
echo '8f39fb16437f4c4a1d67e270bd69b9b142ab07cca83ec95a47ffbad2185f0842  q/ic8/ic_deltab
92a0c0f1ddaf2d9af51218e4a109807fb9963794771baf8a20d1bb3daa6f252a  l/ic8/ic_deltab'|sha256sum --strict --status -c -
sha256sum revision.txt job.sbatch policy.txt *.py early.npz "$src/artifacts.sha256" {q,l}/{ic8/ic_deltab,summary.json} >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_match_ic.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json initial.npz *.csv >artifacts.sha256
echo PEAK_IC_MATCH_VERIFIED >COMPLETE
