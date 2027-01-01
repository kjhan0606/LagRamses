#!/bin/bash
#SBATCH --job-name=rar-g451-stellar-history
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_history_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 2 && $1 =~ ^[0-9a-f]{40}$ && $2 == controls && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_stellar_history.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_stellar_history_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read archived star-forming boxes. No simulation runs, snapshots or backups.' >policy.txt
for name in g451_stellar_history test_g451_stellar_history g451_stellar_history_controls \
            g451_population g451_live_header peak_qpp_p3_epoch zoom_stellar_groups ramses_snapshot_units; do
    show "tools/$name.py" >"$name.py"
done
l=$base/runs/peak_l_p3r_AddKbgNh
q=$base/runs/g451_q_transition_Zlm22Usm
show results/peak_l_p3r_1792182/logs.sha256 |
    awk -v dir="$l" '$2~/^(continuous|resume)\/output_0000[12]\/data_0000[12]\.h5$/ {print $1 "  " dir "/" $2}' >sources.sha256
show results/g451_q_transition_1919507/snapshots.sha256 |
    awk -v dir="$q" '{print $1 "  " dir "/" $2}' >>sources.sha256
[[ $(wc -l <sources.sha256) == 13 ]]
sha256sum --strict --status -c sources.sha256
awk '$2~/^.*peak_l_p3r_AddKbgNh\/resume\/output_00001\//{next} {print $2}' sources.sha256 |
    sed -E 's/data_([0-9]+).h5$/info_\1.txt/' | xargs sha256sum >headers.sha256
[[ $(wc -l <headers.sha256) == 12 ]]
sha256sum job.sbatch revision.txt policy.txt sources.sha256 headers.sha256 *.py >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_stellar_history >tests.txt 2>&1
"$py" -sB g451_stellar_history_controls.py >controls.json
sha256sum --strict --status -c inputs.sha256 headers.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 headers.sha256 tests.txt controls.json >artifacts.sha256
echo G451_STELLAR_HISTORY_CONTROLS_MEASURED >COMPLETE
