#!/bin/bash
#SBATCH --job-name=rar-g451-apertures39
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_apertures39_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_apertures39_%j.err
set -euo pipefail
umask 077
module purge
module load gnu14
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_apertures39.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_apertures39_$SLURM_JOB_ID
pair=$base/analysis/g451_pair_update_1923299
run=$base/runs/g451_z39_l_1913267
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq 'G451_PAIR_VERIFIED z39' "$pair/COMPLETE"
grep -Fxq e7331a8325078fe6eef3141507d146ec789888ad "$pair/revision.txt"
test ! -e "$pair/FAILED"
(cd "$pair"; sha256sum --strict --status -c artifacts.sha256)
cp "$pair"/{snapshots.txt,report.json} .
read -r stage l q extra <snapshots.txt
[[ $stage == z39 && -z $extra && $l == "$run/output_00005/data_00005.h5" ]]
[[ $q == "$base/runs/g451_z39_q_1910324/output_00005/data_00005.h5" ]]
[[ -f $l && $(realpath "$l") == "$l" ]]
grep -Fxq 'G451_Z39_VERIFIED l' "$run/COMPLETE"
grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$pair/sources.sha256"
(cd "$run"; grep -Fq '  output_00005/data_00005.h5' checkpoint.sha256
 grep -Fq '  output_00005/info_00005.txt' checkpoint.sha256
 sha256sum --strict --status -c checkpoint.sha256)
sha256sum "$pair"/{snapshots.txt,report.json,artifacts.sha256,sources.sha256,COMPLETE} "$run/checkpoint.sha256" >parents.sha256
show results/g451_rar_inputs_1923559/apertures.json >apertures.json
show results/g451_overdensity_1911018/resolution.json >resolution.json
show results/g451_rar_inputs_1923559/particles_artifacts.sha256 |grep '  apertures.json$' | sha256sum --strict --status -c -
show results/g451_overdensity_1911018/artifacts.sha256 |grep '  resolution.json$' |sha256sum --strict --status -c -
for f in g451_apertures39 test_g451_apertures39 g451_radial_purity test_g451_radial_purity ramses_snapshot_units;do
    show tools/$f.py >"$f.py"
done
sha256sum *.py *.json snapshots.txt parents.sha256 revision.txt job.sbatch >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
export TMPDIR="$out"
"$py" -sB -m unittest -v test_g451_radial_purity test_g451_apertures39 >tests.txt 2>&1
"$py" -sB g451_apertures39.py >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 tests.txt comparison.json >artifacts.sha256
echo G451_APERTURES39_MEASURED >COMPLETE
