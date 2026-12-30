#!/bin/bash
#SBATCH --job-name=rar-g451-axis-z49
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=9G
#SBATCH --time=00:12:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_tidal_axes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_tidal_axes_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
[[ "$rev" =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_tidal_axes.sbatch)
run=$base/runs/g451_step621_l_1804836
dump=output_00004/data_00004.h5
grep -Fxq 'G451_STEP621_VERIFIED l' "$run/COMPLETE"
test ! -e "$run/FAILED"
test -f "$run/$dump" && test ! -L "$run/$dump"
(cd "$run"
 grep -Fq "  $dump" checkpoint.sha256
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
dir=$base/analysis/g451_tidal_axes_${SLURM_JOB_ID:?}
mkdir "$dir"
cd "$dir"
trap 'echo "$LINENO" > FAILED' ERR
export MPLCONFIGDIR="$dir/mpl"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read one LCDM output and archived tides. No evolution, dumps or backups." > policy.txt
stage(){
    local parent=$1 file=$2 dest=$3
    show "results/$parent/$file" > "$dest"
    show "results/$parent/artifacts.sha256" | awk -v f="$file" -v dest="$dest" '$2==f {print $1 "  " dest; n++} END{if(n!=1)exit 1}' >>parents.sha256
}
stage g451_env_1894990 checks.json archive.json
stage g451_tides_1895266 tides.csv earlier.csv
stage g451_envnext_1895029 fields.csv fields.csv
stage g451_envnext_1895029 latest.txt latest.txt
stage g451_pair_update_1890162 measurements.json measurements.json
stage g451_pair_update_1890162 sources.sha256 previous.sha256
sha256sum --strict --status -c parents.sha256
grep -Fxq "$run/$dump" latest.txt
sha256sum "$run"/{summary.json,artifacts.sha256,checkpoint.sha256} >sources.sha256
while read -r line; do grep -Fxq "$line" previous.sha256; done <sources.sha256
for f in g451_tidal_axes g451_tides g451_env g451_envnext g451_six g451_expansion \
    g451_mode_forces g451_paired_force g451_box_expansion g451_gas_peaks g451_birth_conditions \
    peak_uniform_force ramses_snapshot_units lcdm_g205_spatial_refinement_z49 \
    lcdm_g434_trace_density zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
sha256sum job.sbatch *.py *.txt *.json earlier.csv fields.csv *.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_tidal_axes.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parents.sha256 sources.sha256 \
    latest.txt lcdm_tides.csv checks.csv axes.csv angles.pdf angles.png >artifacts.sha256
echo G451_TIDAL_AXES_VERIFIED_step621 > COMPLETE
