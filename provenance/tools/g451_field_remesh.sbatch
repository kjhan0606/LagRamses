#!/bin/bash
#SBATCH --job-name=rar-g451-field-remesh
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:05:00
#SBATCH --mem=2G
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_field_remesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_field_remesh_%j.err
set -euo pipefail
umask 077
module purge
module load gnu14
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_field_remesh.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_field_remesh_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for name in g451_field_remesh g451_energy_audit g451_thermal lcdm_g205_spatial_refinement_z49 ramses_snapshot_units; do
    show "provenance/tools/$name.py" >"$name.py"
done
for name in check_grafic_zoom_reader check_qumond_cosmo_step; do
    show "tests/$name.py" >"$name.py"
done
show provenance/results/g451_pair_update_1890162/measurements.json >measurements.json
show provenance/results/g451_energy_audit_1871985/ledger.json >ledger.json
ln -s "$base/runs/g451_z39_q_1910324" z39
ln -s "$base/runs/g451_z29_q_1913546" z29
test z39/output_00005/data_00005.h5 -ef z29/output_00005/data_00005.h5
grep -Fxq 'G451_Z39_VERIFIED q' z39/COMPLETE
cat >parents.sha256 <<'EOF'
d8239a7058deee93b5e74f47ae6826662065c0c215b92cdef99fbc03f6978dd3  measurements.json
88ebaf3328a1eb7097aa58812bd667d841b072b5260957ad8bdbf151a8039577  ledger.json
cc9f63817b93857949d246c2de42a34b1eb8e777d94d966587c6582c1fea4535  z39/effective.nml
c01efe7ef06a70885c850a7694789477c88103848b8736b880829215c3c1f7e0  z29/effective.nml
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  z39/ramses_final3d
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  z29/ramses_final3d
aa48c5164d8e2d7ef9e6fbab69d740b48adf4b734d244e7086f853b7eb028031  z39/rank_0.log
EOF
sha256sum --strict --status -c parents.sha256
sha256sum *.py job.sbatch revision.txt parents.sha256 >inputs.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_field_remesh.py >report.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt inputs.sha256 parents.sha256 report.json >artifacts.sha256
echo G451_FIELD_REMESH_CHECKED >COMPLETE
