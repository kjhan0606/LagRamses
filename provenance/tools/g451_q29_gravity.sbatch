#!/bin/bash
#SBATCH --job-name=rar-g451-q29-gravity
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_gravity_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_q29_gravity.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_q29_gravity_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Text headers and compact ring tables only. No dumps, backups or HDF5 reads.' >policy.txt
for name in g451_q29_gravity test_g451_q29_gravity ramses_snapshot_units zoom_paired_ages; do
    show "tools/$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest -v test_g451_q29_gravity >tests.txt 2>&1
src=$base/analysis/g451_q29_kinematics_1924009
(cd "$src"
 test ! -e FAILED
 grep -Fxq G451_Q29_KINEMATICS_VERIFIED COMPLETE
 sha256sum --strict --quiet -c artifacts.sha256)
sha256sum "$src"/{COMPLETE,artifacts.sha256,kinematics.json} >parents.sha256
show results/g451_q29_kinematics_1924009/measured/kinematics.json >kinematics.json
cmp kinematics.json "$src/kinematics.json"
show results/g451_background_acceleration_20270101/relative_gravity.json >reference.json
echo '7475cc571cfd9befcafc2335b81ca8f676c2c93d1af820025f78ab3cace16a7f  kinematics.json
118d2ed789d4b9053084f7ea3e1cb4b2745d8913e80171ed10e5a14e18a9da15  reference.json' | sha256sum --strict -c -
stage_header(){
    local run="$base/runs/g451_z${1}_q_$2" info="output_$3/info_$3.txt"
    (cd "$run"
     test ! -e FAILED
     echo "$4  checkpoint.sha256" | sha256sum --strict -c -
     grep -Fxq "$(sha256sum "$info")" checkpoint.sha256)
    cp "$run/$info" "z$1.info"
    sha256sum "$run/$info" "$run/checkpoint.sha256" >>parents.sha256
}
stage_header 39 1910324 00005 3de6f8bda8672bb0d118322c071882f9eb5a46305ed8a710c0a88a07e8f48f37
stage_header 29 1913546 00006 35876fd3e0a19aa336f0398683b6b2ff7c51de3f762369cc6dec79716859f958
sha256sum *.py *.info job.sbatch revision.txt policy.txt reference.json kinematics.json >inputs.sha256
"$python" -sB g451_q29_gravity.py >gravity.json
sha256sum --strict --quiet -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 parents.sha256 tests.txt gravity.json >artifacts.sha256
echo G451_Q29_GRAVITY_VERIFIED >COMPLETE
