#!/bin/bash
#SBATCH --job-name=rar-short-proj
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_projection_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/peak_short_projection.sbatch)
out=$base/analysis/peak_short_projection_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read archived density snapshots and recompute initial sources only. No evolution, snapshots or backups. 1 GiB disk allowance.' >policy.txt
show tools/peak_short_projection.py >projection.py
show tools/peak_short_mixing.py >mix.py
show tools/peak_uniform_force.py >peak_uniform_force.py
show results/peak_short_law_1794887/initial_force.csv >reference.csv
show results/peak_short_ic_1794801/fields.json >audit.json
for d in peak_reference_gate_1781075 peak_short_1794801_q_gate;do
    cmp "$base/runs/$d/artifacts.sha256" <(show results/$d/artifacts.sha256)
    (cd "$base/runs/$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$base/runs/$d"/{artifacts.sha256,inputs.sha256,rank_0.log} >>inputs.sha256
done
ln -s "$base/runs/peak_reference_gate_1781075/ic8" full
ln -s "$base/runs/peak_short_1794801_q_gate/ic8" cut
sha256sum {full,cut}/ic_{deltab,velb{x,y,z}} *.py reference.csv audit.json job.sbatch revision.txt policy.txt >>inputs.sha256
for name in g434_matched_density lcdm_g434_mode_pairs rar_zoom_source analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show "tools/$name.py" >"$name.py"
done
for name in mix.py peak_uniform_force.py;do
    cmp "$name" <(show "results/peak_short_mixing_1795576/$name")
done
show results/peak_short_mixing_1795576/response.csv >response.csv
show results/peak_short_law_1794887/interaction.csv >interaction.csv
show results/peak_short_law_1794887/gravity.csv >gravity.csv
ln -s "$base/runs/peak_reference_epoch_1781089" full_q
ln -s "$base/runs/peak_reference_newton_1790987" full_n
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  full_q/artifacts.sha256
f97953423f5bf21ac6f2d207f0d0e589dce6d51c35fc1a92f5c88c6f76b48113  full_n/artifacts.sha256' |sha256sum --strict --status -c -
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
        cmp "$tag/ic_deltab" "$d/ic8/ic_deltab"
        sha256sum "$d"/{artifacts.sha256,inputs.sha256,output_00001/data_00001.h5} >>inputs.sha256
    done
done
sha256sum *.py *.csv >>inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB projection.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum *.py job.sbatch inputs.sha256 revision.txt policy.txt *.csv audit.json progress.txt checks.json >artifacts.sha256
echo PEAK_SHORT_PROJECTION_VERIFIED >COMPLETE
