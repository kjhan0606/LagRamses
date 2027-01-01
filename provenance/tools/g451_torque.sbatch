#!/bin/bash
#SBATCH --job-name=rar-g451-torque
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_torque_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_torque_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[0-9]+$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
[[ $(git -C "$repo" rev-parse --show-toplevel) == "$repo" ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_torque.sbatch)
out=$base/analysis/g451_torque_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_torque test_g451_torque g451_paired_force g451_birth_conditions \
         peak_uniform_force lcdm_g205_spatial_refinement_z49 ramses_snapshot_units zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done

stage(){
    local src=$1 name=$2 dest=$3 manifest=${4:-artifacts.sha256} expected
    show "results/$src/$name" >"$dest"
    expected=$(show "results/$src/$manifest" | awk -v name="$name" '$2==name {print $1}')
    [[ $expected =~ ^[a-f0-9]{64}$ ]]
    printf '%s  %s\n' "$expected" "$dest" | sha256sum --strict --status -c -
}
stage g451_shear_1898023 fits.json early.json grammar.sha256
stage g451_shear_1898023 snapshots.txt early.txt grammar.sha256
stage g451_shear_1898087 fits.json late.json
stage g451_shear_1898087 snapshots.txt late.txt
stage g451_moments_1892394 moments.json moments.json
stage g451_paired_force_1892697 paired.json paired.json
test "$(wc -l <early.txt)" == 4
test "$(wc -l <late.txt)" == 1
[[ $(awk 'NR==4 {print $1,$2,$3}' early.txt) == "step621 q_only $(awk '{print $3}' late.txt)" ]]
{ head -3 early.txt; cat late.txt; } >snapshots.txt
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_torque >tests.txt 2>&1
"$py" -sB -c 'from g451_paired_force import tests; tests()' >>tests.txt
while read -r epoch l q; do
    for m in l q; do
        p=${!m}
        [[ $p == "$base"/runs/g451_"$epoch"_"$m"_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"
         test -s COMPLETE; test ! -e FAILED
         grep -Fq "  ${p#"$dir"/}" checkpoint.sha256
         grep -Fq '  summary.json' artifacts.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
         grep -F '  effective.nml' inputs.sha256 |sha256sum --strict --status -c -)
        sha256sum "$dir"/{COMPLETE,artifacts.sha256,checkpoint.sha256,summary.json,effective.nml} >>sources.sha256
    done
done <snapshots.txt
sha256sum *.py *.json early.txt late.txt sources.sha256 snapshots.txt revision.txt job.sbatch >inputs.sha256
"$py" -sB g451_torque.py | tee diagnostics.txt
sha256sum --status --strict -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 snapshots.txt tests.txt diagnostics.txt torque.json >artifacts.sha256
echo G451_TORQUE_VERIFIED >COMPLETE
