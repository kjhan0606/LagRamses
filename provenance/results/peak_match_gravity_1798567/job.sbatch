#!/bin/bash
#SBATCH --job-name=rar-peak-law
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_match_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_match_gravity_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=gravity
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_match_gravity.sbatch)
out=$base/analysis/peak_match_gravity_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only periodic peak matching. Mode $mode. No simulations, snapshots or backups. 1 GiB budget." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_match_gravity peak_match9 peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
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
ln -s "$base/runs/peak_reference_epoch_1781089" full_q
ln -s "$base/runs/peak_reference_newton_1790987" full_n
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  full_q/artifacts.sha256
f97953423f5bf21ac6f2d207f0d0e589dce6d51c35fc1a92f5c88c6f76b48113  full_n/artifacts.sha256' |sha256sum --strict --status -c -
sha256sum revision.txt job.sbatch policy.txt *.py early.npz "$src/artifacts.sha256" >inputs.sha256
for b in q n;do
    name=peak_short_1794801_${b}_epoch
    ln -s "$base/runs/$name" "cut_$b"
    cmp "cut_$b/artifacts.sha256" <(show "results/$name/artifacts.sha256")
    cmp "cut_$b/effective.nml" "full_$b/effective.nml"
    for tag in full cut;do
        d=${tag}_$b
        (cd "$d"
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256
         if [[ $tag == cut ]];then sha256sum --strict --status -c products.sha256;fi)
        sha256sum "$d"/{effective.nml,artifacts.sha256,summary.json,ic8/ic_deltab,output_00001/data_00001.h5} >>inputs.sha256
    done
done
for tag in full cut;do
    cmp "${tag}_q/effective.nml" <(sed 's/^ use_mond=.false.$/ use_mond=.true./' "${tag}_n/effective.nml")
    for file in ic_deltab ic_velb{x,y,z};do cmp "${tag}_q/ic8/$file" "${tag}_n/ic8/$file";done
done
/home/kjhan/miniconda3/bin/python -sB peak_match_gravity.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json positions.npz *.csv >artifacts.sha256
echo PEAK_MATCH_GRAVITY_VERIFIED >COMPLETE
