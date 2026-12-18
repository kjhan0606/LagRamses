#!/bin/bash
#SBATCH --job-name=rar-agn-tag
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_agn_tracer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_agn_tracer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_agn_tracer_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_agn_tracer.sbatch")
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Isolated CPU selector and scalar transport tests only. No simulation or snapshots." > policy.txt
git -C "$repo" archive e50c782e51da8ac00b5136493d57eae015caef33 tests/{run_rar_birth_mask.sh,test_rar_birth_mask.f90} patch/lagRamses/{amr_parameters.jaehyun,agn_feedback_deposition,read_hydro_params,sink_particle.kjhan,star_formation.kjhan}.f90 | tar xf -
sha256sum tests/* patch/lagRamses/* > inputs.sha256
file=patch/lagRamses/sink_particle.kjhan.f90
mv "$file" fixed.f90
git -C "$repo" show "88de26112c17d4da05f9cecdf56a41f765e2affb:$file" > "$file"
if bash tests/run_rar_birth_mask.sh > before.txt 2>&1;then exit 1;fi
grep -q 'ERROR STOP 201' before.txt
mv fixed.f90 "$file"
bash tests/run_rar_birth_mask.sh > after.txt 2>&1
grep -Fq 'RAR birth mask and donor fraction checks passed' after.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 before.txt after.txt > artifacts.sha256
echo ZOOM_AGN_TRACER_VERIFIED > COMPLETE
