#!/bin/bash
#SBATCH --job-name=rar-gas-pk
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_spectra_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_spectra_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_spectra.sbatch")
out=$base/analysis/peak_parent_spectra_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_spectra,peak_uniform_force,peak_growth_projection,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
case "$2" in
    minmod|refined|gravity)
        items=(q:q:minmod_1774530:Q100_EPOCH l:l:1774585:LCDM100_EPOCH)
        if [[ $2 == refined ]];then
            items+=(qfine:q:minmod_fine_1776009:Q100_EPOCH fine:l:1775998:LCDM100_QUARTER)
        elif [[ $2 == gravity ]];then
            items+=(n:n:minmod_1774584:N100_EPOCH)
        fi
        touch inputs.sha256 ;;
    control) items=(old_n:n:1773038:N100_EPOCH)
        git -C "$repo" show "$rev:provenance/results/peak_parent_energy_1773599/summary.json" > energy.json
        sha256sum energy.json > inputs.sha256 ;;
    pair) items=(q:q:1773594:Q100_EPOCH n:n:1773595:N100_EPOCH l:l:1773600:LCDM100_EPOCH fine:l:1773696:LCDM100_QUARTER)
        touch inputs.sha256 ;;
    *) exit 2 ;;
esac
args=()
for item in "${items[@]}";do
    IFS=: read -r name branch job marker <<< "$item"
    root=$base/runs/peak_parent_${branch}epoch_$job
    # Job 1775998 wrote the generic marker despite its verified smaller step cap.
    if [[ "$root" == "$base/runs/peak_parent_lepoch_1775998" ]];then
        grep -Fxq c73f0f6bf95b25fc5e90f2892ce2e354e6bed66a "$root/revision.txt"
        grep -Fxq ' aexp_step_limit=0.025' "$root/effective.nml"
        cmp "$base/runs/peak_parent_lepoch_1774585/effective.nml" <(sed '/^ aexp_step_limit=0.025$/d' "$root/effective.nml")
        grep -Eq '"steps": 28,' "$root/summary.json"
        marker=LCDM100_EPOCH
    fi
    (cd "$root";grep -Fxq "${marker}_VERIFIED" COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
    if [[ $2 == minmod || $2 == refined || $2 == gravity ]];then
        grep -Fxq ' slope_type=1' "$root/effective.nml"
        if [[ $name == q ]];then
            qroot=$root
        else
            cmp "$qroot/selection.json" "$root/selection.json"
        fi
    fi
    sha256sum "$root"/{inputs.sha256,artifacts.sha256,summary.json,ic8/ic_deltab,ic8/ic_velb?,output_00001/{data_00001.h5,info_00001.txt}} >> inputs.sha256
    args+=("$name=$root")
done
sha256sum job.sbatch revision.txt provenance/tools/*.py tests/*.py >> inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_spectra.py "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum bands.csv summary.json inputs.sha256 job.sbatch revision.txt > artifacts.sha256
if [[ -f cross.csv ]];then sha256sum cross.csv shells.csv >> artifacts.sha256;fi
if [[ -f projection.csv ]];then sha256sum projection.csv filtered.csv >> artifacts.sha256;fi
echo GAS_SPECTRA_VERIFIED > COMPLETE
