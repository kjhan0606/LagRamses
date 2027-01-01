#!/bin/bash
#SBATCH --job-name=rar-g451-ic-gauge
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_ic_density_gauge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_ic_density_gauge_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
py=/home/kjhan/miniconda3/bin/python3
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 4 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_ic_density_gauge.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 64*1024*1024 ))
ic=$base/initial_conditions
paired=$ic/g451_l13_ic_pair_1912083
archive=$base/analysis/qumond_z99_l13_1767533
parent=$base/analysis/qumond_z99_initial_1758428
test -d "$parent/source/camb"
grep -Fxq G451_L13_IC_PAIR_VERIFIED "$paired/COMPLETE"
grep -Fxq QUMOND_Z99_L13_TRANSFER_MEASURED "$archive/COMPLETE"
grep -Fxq Z99_TRANSFER_DIAGNOSTIC_ONLY "$parent/COMPLETE"
root=$base/analysis/g451_ic_density_gauge_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
verify(){
    local dir=$1 manifest=$2 file=$3
    (cd "$dir"; awk -v file="$file" '$2 == file {print; count++} END {if (count != 1) exit 1}' "$manifest" |
                 sha256sum --strict --status -c -)
    sha256sum "$dir/$file" >>parents.sha256
}
verify "$ic/lcdm_peak_l13_ic_1772684" artifacts.sha256 transfer_z99.dat
verify "$ic/qumond_peak_l13_ic_1768731" inputs.sha256 transfer_z99.dat
verify "$archive" artifacts.sha256 fine_tighter/samples.npz
verify "$archive" artifacts.sha256 fine_tighter/settings.json
for model in l q; do
    verify "$paired" inputs.sha256 "$model/music.conf"
    verify "$paired" artifacts.sha256 "$model/music.log"
    sha256sum "$paired/$model/music.conf_log.txt" >>parents.sha256
done
(cd "$parent"; sha256sum --strict --status -c "$archive/camb_binaries.sha256")
sha256sum "$archive/camb_binaries.sha256" "$parent/source/camb/camblib.so" >>parents.sha256
for name in g451_ic_density_gauge qumond_camb_thermo_probe test_g451_ic_density_gauge; do
    show "$name.py" >"$name.py"
done
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf 'Reproduce a linear CAMB transfer and compare density gauges in memory. 64 MiB reserved, %s bytes free. Zero GRAFIC fields, RAMSES snapshots or backups.\n' "$free" >policy.txt
sha256sum job.sbatch *.py revision.txt policy.txt parents.sha256 >inputs.sha256
export RAR_TC_HMIN=1e-9 RAR_INIT_HMIN=1e-9
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$parent/source"
srun --ntasks=1 --cpus-per-task=4 "$py" -B -m unittest -v test_g451_ic_density_gauge >tests.log 2>&1
srun --ntasks=1 --cpus-per-task=4 "$py" -B g451_ic_density_gauge.py replay "$base" >replay.log 2>&1
srun --ntasks=1 --cpus-per-task=4 "$py" -B g451_ic_density_gauge.py audit "$base" >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 parents.sha256 tests.log replay.log gr_replay/{samples.npz,settings.json} comparison.json >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_IC_DENSITY_GAUGE_VERIFIED >COMPLETE
