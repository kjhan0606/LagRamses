#!/bin/bash
#SBATCH --job-name=rar-l100-time
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_ltime_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_ltime_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
fine=${2:?fine run}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_ltime.sbatch")
out=$base/analysis/peak_parent_ltime_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$fine" > fine_job.txt
verify() (cd "$1"; grep -Fxq "$2" COMPLETE;sha256sum -c --strict --status artifacts.sha256 inputs.sha256)
prior=$base/analysis/peak_parent_sites_1773452
verify "$prior" freeze_VERIFIED
cmp "$prior/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_parent_sites_1773452/artifacts.sha256")
cp "$prior/sites.npz" .
extra=()
case ${3:-baseline} in
    baseline) qid=1773594; lid=1773600;;
    both) qid=minmod_1774530; lid=1774585;extra=(qfine:q:minmod_fine_1776009:Q100_EPOCH);;
    minmod) qid=minmod_1774530; lid=1774585;;
    *) exit 2;;
esac
for item in q:q:$qid:Q100_EPOCH l:l:$lid:LCDM100_EPOCH fine:l:$fine:LCDM100_QUARTER "${extra[@]}";do
    IFS=: read -r label model job marker <<< "$item"
    d=$base/runs/peak_parent_${model}epoch_$job
    # Job 1775998 wrote the generic marker despite its verified smaller step cap.
    if [[ "$d" == "$base/runs/peak_parent_lepoch_1775998" ]];then
        grep -Fxq c73f0f6bf95b25fc5e90f2892ce2e354e6bed66a "$d/revision.txt"
        grep -Fxq ' aexp_step_limit=0.025' "$d/effective.nml"
        cmp "$base/runs/peak_parent_lepoch_1774585/effective.nml" <(sed '/^ aexp_step_limit=0.025$/d' "$d/effective.nml")
        grep -Eq '"steps": 28,' "$d/summary.json"
        marker=LCDM100_EPOCH
    fi
    verify "$d" "${marker}_VERIFIED"
    ln -s "$d/output_00001/data_00001.h5" "$label.h5"
    cp "$d/summary.json" "$label.json"
    cp "$d/effective.nml" "$label.nml"
    if [[ $label == fine ]];then
        cmp l.ic "$d/ic8/ic_deltab"
        grep -Fxq ' aexp_step_limit=0.025' fine.nml
        cmp l.nml <(sed '/^ aexp_step_limit=0.025$/d' fine.nml)
    elif [[ $label == qfine ]];then
        cmp q.ic "$d/ic8/ic_deltab"
        cmp q.nml <(sed 's/^ nstepmax=1600$/ nstepmax=800/' qfine.nml)
    else
        ln -s "$d/ic8/ic_deltab" "$label.ic"
    fi
done
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_ltime,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt fine_job.txt *.h5 *.ic *.nml *.json sites.npz provenance/tools/*.py tests/*.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_ltime.py > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum summary.json samples.npz inputs.sha256 job.sbatch revision.txt fine_job.txt > artifacts.sha256
echo LCDM_TIMESTEP_COMPARED > COMPLETE
