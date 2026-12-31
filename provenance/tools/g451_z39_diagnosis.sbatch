#!/bin/bash
#SBATCH --job-name=rar-g451-z39-q-diagnosis
#SBATCH --partition=normal,debug
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:18:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_q_diagnosis_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_q_diagnosis_%j.err
set -Eeuo pipefail
umask 077
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
[[ ${SLURM_CPUS_PER_TASK:-0} == 2 ]]
rev=$1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $rev =~ ^[0-9a-f]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
q=$base/runs/g451_z39_q_1910324
l=$base/runs/g451_z39_l_1804895
prior=$base/analysis/g451_pair_update_1890162
(cd "$q"; grep -Fxq 'G451_Z39_VERIFIED q' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 logs.sha256 checkpoint.sha256)
(cd "$l"; test ! -e COMPLETE
 grep -Fxq 00005 output_00005/COMPLETE
 sha256sum --strict --status -c inputs.sha256
 cmp job.sbatch <(git -C "$repo" show 0f94734c98e34b804c43d216366280fd8039a6d2:provenance/tools/g451_resume.sbatch))
(cd "$prior"; grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/g451_z39_q_diagnosis_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf '%s\n' 'Two single-threaded workers read the verified QUMOND gas and diagnose the rejected Lambda CDM HLLC run independently. Save compact tables only, with zero snapshots and backups.' >policy.txt
sacct -j 1804895,1910324 --format=JobIDRaw,State,ExitCode,Elapsed,MaxRSS,End -P >accounting.psv
grep -Eq '^1804895\|FAILED\|' accounting.psv
grep -Eq '^1804895\.0\|COMPLETED\|0:0\|' accounting.psv
sha256sum "$q"/{artifacts.sha256,checkpoint.sha256,logs.sha256} "$l"/{inputs.sha256,rank_*.log,output_00005/info_00005.txt} \
    "$prior"/{artifacts.sha256,parent_cells.csv.gz,sample.csv.gz,report.json,measurements.json} >parents.sha256
cp "$prior/parent_cells.csv.gz" .
cp "$prior/sample.csv.gz" step621.csv.gz
cp "$prior/measurements.json" step621_measurements.json
for f in g451_region_history g451_centre_rings g451_gas_report g451_rotation_extent zoom_tag_spin \
         g451_birth_conditions g451_rank_epoch g451_writer lcdm_g205_spatial_refinement_z49 \
         ramses_snapshot_units zoom_inner_spin zoom_paired_ages rar_zoom_ring_forces \
         rar_zoom_gas_rotation ngc2403_radial_contrast lcdm_g434_trace_density; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
git -C "$repo" show "$rev:provenance/tools/g451_z39_diagnose.py" >diagnose.py
sha256sum job.sbatch revision.txt policy.txt accounting.psv parents.sha256 *.py parent_cells.csv.gz step621.csv.gz step621_measurements.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB diagnose.py "$q" "$l"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt accounting.psv parents.sha256 inputs.sha256 result.json >artifacts.sha256
echo G451_Q39_AND_HLLC_DIAGNOSTIC_VERIFIED >COMPLETE
