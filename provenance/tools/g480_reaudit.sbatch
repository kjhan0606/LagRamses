#!/bin/bash
#SBATCH --job-name=rar-g480-recheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_reaudit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_reaudit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_reaudit.sbatch")
free=$(df -B1 --output=avail "$ic" | tail -1)
test "$free" -gt 42949672960
z=${2:?}
case "$z" in
    49) src=$ic/lcdm_g480_fluid_1762772; gen=bd83254867ad1ab535de5ea03dde165ada08db6d; suffix= ;;
    99) src=$ic/lcdm_g480_fluid99_1762901; gen=3bcab07044a01c910e7fe080bdbb39b8343d302f; suffix=99 ;;
    *) exit 2 ;;
esac
root=$ic/g480_reaudit_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
export PYTHONOPTIMIZE=0 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
map=$base/analysis/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy
low=$ic/dmo_g480_l11_1758457
old=provenance/results/g480_ic_1758457
tools=provenance/tools
git -C "$repo" archive "$rev" "$tools"/{g480_fluid,g480_displaced,g480_rawfloor,lcdm_g434_trace_density,lcdm_g434_displaced}.py "$old" provenance/results/ngc1744_regions_1758353 | tar -xf -
grep -Fxq "$gen" "$src/revision.txt"
cmp "$src/job.sbatch" <(git -C "$repo" show "$gen:$tools/g480_fluid.sbatch")
(cd "$src"; sha256sum -c --status inputs.sha256 parents.sha256)
cmp "$old/artifacts.sha256" "$low/artifacts.sha256"
cmp "$old/inputs.sha256" "$low/inputs.sha256"
(cd "$low"; sha256sum -c --status inputs.sha256 artifacts.sha256)
cmp "$low/points.txt" "$src/points.txt"
echo "$rev" > revision.txt
cp "$0" job.sbatch
cp "$src"/{storage.txt,points.txt,parents.sha256} .
cp "$src/job.sbatch" generator.sbatch
cp "$src/revision.txt" generator.txt
ln -s "$src"/{work,ics,MUSIC,music.log,transfer_z*.dat} .
sha256sum "$src/inputs.sha256" "$src/parents.sha256" >> parents.sha256
sha256sum -c --status parents.sha256
grep -Fxq "zstart = $z" work/music.conf
grep -Fxq "transfer_file = ../transfer_z$z.dat" work/music.conf
grep -Fxq "baryons = yes" work/music.conf
fields=(ics/level_*/ic_*)
test "${#fields[@]}" -eq 48
sha256sum work/music.conf points.txt storage.txt job.sbatch revision.txt generator.sbatch generator.txt parents.sha256 > inputs.sha256
grep -Fq 'Done!' music.log
for species in CDM baryon; do
    test "$(grep -Fc "Writing $species velocities" work/music.conf_log.txt)" -eq 3
done
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' music.log; then touch FAILED; exit 1; fi
grep '  work/wnoise_' "$old/artifacts.sha256" > noise.sha256
test "$(wc -l < noise.sha256)" -eq 4
sha256sum -c --status noise.sha256
env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_fluid.py" "verify$suffix" "$low" "$map"
env -u LD_LIBRARY_PATH "$py" -B "$tools/g480_rawfloor.py" .
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 noise.sha256 music.log work/music.conf_log.txt audit.json displaced.json by_parent.csv density_status.txt summary.csv ics/level_*/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G480_FLUID_IC_AUDITED > COMPLETE
