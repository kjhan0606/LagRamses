#!/bin/bash
#SBATCH --job-name=rar-trace-growth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_growth_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
kind=$2
out=$base/analysis/zoom_trace_growth_${kind}_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show zoom_trace_growth.sbatch)
cp "$0" job.sbatch
echo "$rev" >revision.txt
for script in zoom_trace_growth lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density;do show "$script.py" >"$script.py";done
case $kind in
control)
    l=peak_qpp_p3_epoch_l_1793175; q=peak_qpp_p3_epoch_q_1793174
    marker=QPP_P3_EPOCH_VERIFIED; hashes=full.sha256; finest=14 ;;
g451|g470)
    if [[ $kind == g451 ]]; then
        seed_id=1801685; q_id=1801899; l_id=1801900
    else
        seed_id=1801818; q_id=1802164; l_id=1802165
    fi
    l=${kind}_epoch_l_$l_id; q=${kind}_epoch_q_$q_id
    marker=${kind^^}_EPOCH_VERIFIED; hashes=checkpoint.sha256; finest=12
    seed=$base/initial_conditions/${kind}_seed_pair_$seed_id
    (cd "$seed"; grep -Fxq "${kind^^}_SHARED_NOISE_Z99_PAIR_VERIFIED" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$seed"/{points.txt,regions.json} . ;;
*) exit 2 ;;
esac
ln -s "$base/runs/$l" l
ln -s "$base/runs/$q" q
for b in l q;do
    (cd "$b"; grep -Fxq "$marker $b" COMPLETE; sha256sum --strict --status -c artifacts.sha256
     grep '  output_00001/data_00001.h5$' "$hashes" >"$out/$b-snapshot.sha256"
     test "$(wc -l <"$out/$b-snapshot.sha256")" = 1
     sha256sum --strict --status -c "$out/$b-snapshot.sha256")
done
case $kind in
 control) cmp {l,q}/site.json; sha256sum q/site.json >selection.sha256 ;;
 g451|g470)
    for b in l q; do
        for field in ic_deltab ic_refmap; do
            [[ "$b/ic$finest/$field" -ef "$seed/$b/ics/level_012/$field" ]]
        done
    done
    sha256sum points.txt regions.json >selection.sha256 ;;
esac
sha256sum *.py selection.sha256 {l,q}-snapshot.sha256 {l,q}/ic$finest/ic_{refmap,deltab} >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB zoom_trace_growth.py "$kind" >growth.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 growth.json cells.csv >artifacts.sha256
echo "$kind TRACE_GROWTH_VERIFIED" >COMPLETE
