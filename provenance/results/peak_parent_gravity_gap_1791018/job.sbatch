#!/bin/bash
#SBATCH --job-name=rar-gravity-gap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_gravity_gap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_gravity_gap_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_gravity_gap.sbatch")
out=$base/analysis/peak_parent_gravity_gap_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$2" >mode.txt
ln -s "$base/runs/peak_reference_epoch_1781089" q
ln -s "$base/runs/peak_reference_epoch_1781202" l
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' | sha256sum --strict --status -c -
for b in q l;do
    (cd "$b"; grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
case "$2" in
    replay) ln -s q n ;;
    matched)
        ln -s "$base/runs/peak_reference_newton_1790987" n
        (cd n;grep -Fxq 'NEWTON_REFERENCE_VERIFIED target' COMPLETE
         grep -Fxq e073c09ae0a24640f6e79a5dce9947f4f7007278 revision.txt
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        cmp n/startup.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_reference_newton_1790980/artifacts.sha256")
        cmp n/effective.nml <(sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml)
        cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' n/inputs.sha256) <(grep -E '  (ic8/|ssp/|ramses_final3d$)' q/inputs.sha256)
        ;;
    *) exit 2 ;;
esac
for name in peak_parent_spectra g434_matched_density lcdm_g434_mode_pairs rar_zoom_source \
    analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units \
    peak_reference_aperture_evolution peak_parent_gravity_gap;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for f in peak_reference_zoom_1781057/pilot.tsv peak_reference_aperture_evolution_1790291/apertures.csv peak_linear_compare_1790932/modes.csv;do
    git -C "$repo" show "$rev:provenance/results/$f" > "${f##*/}"
done
readlink -f q n l >parents.txt
sha256sum revision.txt mode.txt job.sbatch parents.txt *.py *.tsv *.csv {q,n,l}/{inputs.sha256,artifacts.sha256,summary.json} >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_parent_gravity_gap.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt mode.txt job.sbatch parents.txt inputs.sha256 bands.csv sites.csv >artifacts.sha256
echo "PARENT_GRAVITY_GAP_VERIFIED $2" >COMPLETE
