#!/bin/bash
#SBATCH --job-name=rar-linear-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_linear_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_linear_compare_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_linear_compare.sbatch")
out=$base/analysis/peak_linear_compare_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
case "$2" in
late)
    ln -s "$base/runs/peak_parent_z9_1790857" q
    ln -s "$base/runs/peak_parent_z9_1790858" l
    for b in q l;do
        (cd "$b";grep -Fxq 5619937c8578cc11f13f83371b2a4cd5aeb7cacb revision.txt
         grep -Fxq "PARENT_Z9_VERIFIED $b" COMPLETE
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    done
    cmp l/q_parent.sha256 q/artifacts.sha256 ;;
early)
ln -s "$base/runs/peak_reference_epoch_1781089" q
ln -s "$base/runs/peak_reference_epoch_1781202" l
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' | sha256sum --strict --status -c -
for b in q l;do
    (cd "$b"; grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done ;;
*) exit 2 ;;
esac
echo "$2" >mode.txt
ln -s "$base/analysis/peak_linear_epochs_1790915" linear
ln -s "$base/initial_conditions/peak_reference_ic_1781020" seed
(cd linear;grep -Fxq bc5ca6c7c62ccce9652336d4da4e7a462160ec1a revision.txt
 grep -Fxq LINEAR_EPOCHS_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
seedrev="$rev:provenance/results/peak_reference_ic_1781020"
git -C "$repo" show "$seedrev/inputs.sha256" | grep -E '  (wnoise_0008.bin|normalization.json|[ql]/transfer_z99.dat)$' >seed_inputs.sha256
test "$(wc -l <seed_inputs.sha256)" = 4
(cd seed;sha256sum --strict --status -c "$out/seed_inputs.sha256")
cmp linear/normalization.json seed/normalization.json
git -C "$repo" show "$seedrev/artifacts.sha256" | sed -nE 's@  ([ql])/ics/level_008/(ic_deltab|ic_velb[xyz])$@  \1/ic8/\2@p' >gas.sha256
test "$(wc -l <gas.sha256)" = 8
sha256sum --strict --status -c gas.sha256
for name in peak_parent_spectra g434_matched_density lcdm_g434_mode_pairs rar_zoom_source \
    analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units \
    qumond_parent_spectra lcdm_g434_music_replay peak_linear_compare;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
readlink -f q l linear seed > parents.txt
sha256sum revision.txt job.sbatch *.py mode.txt parents.txt seed_inputs.sha256 gas.sha256 \
    linear/artifacts.sha256 {q,l}/{inputs.sha256,artifacts.sha256,summary.json} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_linear_compare.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.txt seed_inputs.sha256 gas.sha256 modes.csv seed_errors.json mode.txt > artifacts.sha256
echo "LINEAR_COMPARE_VERIFIED $2" > COMPLETE
