#!/bin/bash
#SBATCH --job-name=rar-dr2h-alias
#SBATCH --ntasks=1
#SBATCH --partition=normal
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_alias_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_alias_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/wallaby_dr2h_alias_audit.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/dr2h_alias_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" archive "$rev" provenance/tools/{wallaby_dr2h_alias_audit,wallaby_dr1_alias_audit,rar_paper2_wallaby_frame}.py \
 provenance/results/{wallaby_dr2h_aliases,rar_p2_dr2h_select_1773332/candidates.csv,rar_p2_dr2h_groups_1773311/associations.csv,wallaby_dr2_mom0_inputs/files.csv,wallaby_dr1_paper2_frame/morphology.csv,wallaby_dr1_paper2_identity/centers.csv,wallaby_dr1_aliases/aliases.csv,rar_feature_sample_20261203/centres.csv,phangs_v4_annuli/sources.csv,vertico_viva37_inputs/geometry.tsv,wallaby_dr2_morphology_inputs/morphology.csv,mhongoose_centres/geometry.csv,lvhis_inputs/positions.csv,halogas_1762090/screen.csv,things_meta_1764128/screen.csv,vla_angst_metadata/screen.csv,mhongoose_dr3_screen_inputs/targets.csv,rar_awes_screen_1765671/screen.csv} | tar xf -
for path in rar_feature_sample_20261203/centres.csv phangs_v4_annuli/sources.csv vertico_viva37_inputs/geometry.tsv wallaby_dr2_morphology_inputs/morphology.csv; do
    ln -s "provenance/results/$path" "${path##*/}"
done
sha256sum provenance/results/*/* provenance/tools/*.py >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/wallaby_dr2h_alias_audit.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 identifications.csv overlap.csv >artifacts.sha256
echo DR2H_ALIAS_VERIFIED >COMPLETE
