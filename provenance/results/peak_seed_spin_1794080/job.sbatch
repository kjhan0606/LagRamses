#!/bin/bash
#SBATCH --job-name=rar-seed-spin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=14G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_spin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_spin_%j.err
set -euo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
set -- "$1" calibrated 1782431 1782432
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_seed_spin_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_seed_spin.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
for p in peak_seed_spin ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
stage(){
    ln -s "$base/runs/$2" "$1"
    grep -Fxq "$3" "$1/COMPLETE"
    (cd "$1";sha256sum --strict --status -c artifacts.sha256
     if [[ $1 != l ]];then sha256sum --strict --status -c full.sha256;fi)
    (cd "$1"
     file="$root/$1.ic.sha256"
     grep -E '  ic14/ic_(refmap|deltab|velb[xyz])$' inputs.sha256 > "$file"
     test "$(wc -l < "$file")" = 5
     sha256sum --strict --status -c "$file")
    echo "$1 $2" >> sources.txt
    sha256sum "$1"/{artifacts.sha256,effective.nml,output_00001/info_00001.txt} >> inputs.sha256
}
stage q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
stage n peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
stage l peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED
stage qs "astra_velocity_q_$3" 'SWAPPED_VELOCITY_VERIFIED q'
stage ns "astra_velocity_n_$4" 'SWAPPED_VELOCITY_VERIFIED n'
for branch in q n;do
    cmp "$branch/effective.nml" "${branch}s/effective.nml"
    cmp "$branch/ramses_final3d" "${branch}s/ramses_final3d"
done
for d in ic{8..14};do
    test "$(realpath qs/$d)" = "$(realpath ns/$d)"
    test "$(realpath qs/$d)" = "$(realpath "$base/analysis/astra_velocity_prepare_1782422/$d")"
    for f in ic_deltab ic_refmap ic_pvar_00014;do cmp "q/$d/$f" "qs/$d/$f";done
done
cmp q/ramses_final3d n/ramses_final3d
sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
for d in ic{8..14};do test "$(realpath q/$d)" = "$(realpath n/$d)";done
cmp sources.txt <(git -C "$repo" show "$1:provenance/results/peak_velocity_interaction_1782436/sources.txt")
git -C "$repo" show "$1:provenance/results/peak_velocity_fourway_1782520/summary.json" > prior.json
sha256sum *.py *.json *.ic.sha256 job.sbatch revision.txt mode.txt sources.txt >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB peak_seed_spin.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.txt job.sbatch revision.txt mode.txt summary.json report.txt *.ic.sha256 > artifacts.sha256
echo SEED_SPIN_VERIFIED > COMPLETE
