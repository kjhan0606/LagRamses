#!/bin/bash
#SBATCH --job-name=rar-wave-torque
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_torque_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_torque_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_spin_torque.sbatch)
out=$base/analysis/zoom_spin_torque_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
mkdir full cut
ln -s "$base/runs/peak_reference_epoch_1781089" full/q
ln -s "$base/runs/peak_reference_epoch_1781202" full/l
ln -s "$base/runs/peak_reference_newton_1790987" full/n
show results/peak_zoom_sites_1774962/catalog.tsv >catalog.tsv
show results/peak_short_law_1794887/inputs.sha256 |grep -E '  (full/|/gpfs/|catalog.tsv$)' >source.sha256
sha256sum --strict --status -c source.sha256
for g in g434 g451 g470;do
    show results/zoom_gas_origins_1803870/$g/origins.csv.gz >"$g.csv.gz"
done
show results/zoom_inner_spin_1805225/inputs.sha256 |grep '  g[0-9]*.csv.gz$' |sha256sum --strict --status -c -
for b in q l n;do
    ln -s "$base/runs/peak_short_1794801_${b}_epoch" "cut/$b"
    cmp "full/$b/effective.nml" "cut/$b/effective.nml"
    cmp "full/$b/ramses_final3d" "cut/$b/ramses_final3d"
    for t in full cut;do
        (cd "$t/$b"
         file=artifacts.sha256
         if [[ $t == cut ]];then file=products.sha256;fi
         grep -E '  (output_00001/data_00001.h5|summary.json|rank_0.log|output_00001/info_00001.txt)$' "$file" >"$out/$t-$b.sha256"
         grep -E '  ic8/ic_(deltab|velb[xyz])$' inputs.sha256 >>"$out/$t-$b.sha256"
         test "$(wc -l <"$out/$t-$b.sha256")" = 8
         sha256sum --strict --status -c "$out/$t-$b.sha256")
    done
done
for t in full cut;do
    cmp "$t/n/effective.nml" <(sed 's/^ use_mond=.true.$/ use_mond=.false./' "$t/q/effective.nml")
    cmp "$t/n/ramses_final3d" "$t/q/ramses_final3d"
done
for f in zoom_spin_torque zoom_spin_evolved peak_l13_matter lcdm_g434_music_replay rar_zoom_source ramses_snapshot_units lcdm_g205_spatial_refinement_z49 analyze_qumond_spherical_reference lcdm_g434_trace_density; do
    show "tools/$f.py" >"$f.py"
done
ref=zoom_spin_evolved_1805341
ln -s "$base/analysis/$ref/sites.npz" .
show "results/$ref/artifacts.sha256" |grep '  sites.npz$' >reference.sha256
sha256sum --strict --status -c reference.sha256
sha256sum reference.sha256 *.py *.tsv *.csv.gz *-*.sha256 source.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB zoom_spin_torque.py >summary.txt
sha256sum --strict --status -c inputs.sha256 source.sha256 reference.sha256
sha256sum inputs.sha256 job.sbatch revision.txt torques.csv summary.txt rates.npz >artifacts.sha256
echo ZOOM_SPIN_TORQUE_VERIFIED >COMPLETE
