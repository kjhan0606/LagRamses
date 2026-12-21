#!/bin/bash
#SBATCH --job-name=rar-dr2h-centre-force
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --partition=normal
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_centre_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_centre_force_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/wallaby_dr2h_centre_force.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/dr2h_centre_force_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" archive "$rev" provenance/tools/{wallaby_dr2h_centre_force,rar_paper2_wallaby_force,rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry,rar_paper2_wallaby_sps,ngc2403_fr02_periodic_boxes}.py \
 provenance/results/{rar_p2_dr2h_select_1773332/candidates.csv,rar_p2_dr2h_optical_1769304/{merged_audit,merged_manifest}.csv,rar_p2_dr2h_profiles_1773173/{native_manifest,ancillary_manifest,stellar_profiles,geometry_fits}.csv,rar_p2_dr2h_chancount_1773200/manifest.csv,wallaby_dr2h_paper2_frame/source_metadata.csv,dr2h_centre_1804734/annuli.csv,rar_p2_dr2h_sps_1773341/{reddening,stellar_mass_profiles}.csv,wallaby_dr1_paper2_sps_templates,rar_p2_dr2h_hi_1773203/hi_profiles.csv,rar_p2_dr2h_predict_1773349/accelerations.csv} | tar xf -
(cd provenance/results/wallaby_dr1_paper2_sps_templates && sha256sum --strict --status -c inputs.sha256)
sha256sum provenance/results/*/* provenance/tools/*.py >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
args=()
if [[ ${2:-} == --optical-variants ]]; then
    baseline=/gpfs/kjhan/RAR_QUMOND/analysis/dr2h_centre_force_1804743
    (cd "$baseline"; grep -Fxq DR2H_CENTRE_FORCES_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    args=(--optical-variants)
elif [[ $# != 1 ]]; then
    exit 2
fi
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/wallaby_dr2h_centre_force.py "${args[@]}" >run.log
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 run.log */*.csv central_forces.csv >artifacts.sha256
echo DR2H_CENTRE_FORCES_VERIFIED >COMPLETE
