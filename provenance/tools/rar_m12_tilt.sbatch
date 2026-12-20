#!/bin/bash
#SBATCH --job-name=rar-m12-tilt
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_tilt_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_tilt_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_m12_tilt.sbatch)
out=$base/rar_m12_tilt_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Synthetic NGC 5105 spectra and noise from imaging and catalogue metadata only. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_m12_tilt.py >task.py
root=/home/kjhan/BackUP/rar/data
inp=provenance/results/mhongoose_dr3_screen_inputs
git -C "$repo" archive "$rev" provenance/tools "$inp" |tar xf -
sed '/^data = Path/,$d' provenance/tools/rar_outer_mass.py >provenance/tools/masskernel.py
show results/wallaby_dr2_mom0_inputs/files.csv >wa_files.csv
show results/rar_wallaby_dr2_screen_1765059/screen.csv >screen.csv
for t in overview pairs;do show results/rar_outer_images_1798718/$t.csv >$t.csv;done
show outer_walls_sources_2026-12-21.sha256 >source.sha256
(cd "$root";sha256sum --strict --status -c "$out/source.sha256")
show results/rar_outer_walls_1798776/scans.csv >prior.csv
for t in profiles stellar;do show results/rar_outer_walls_1798776/$t.csv >$t.csv;done
show tools/rar_fire_nativefield.py >native.py
show tools/analyze_qumond_spherical_reference.py >reference.py
show tools/ngc2403_fr02_periodic_boxes.py >stencil.py
show fire_ngc5105_spectra_plan_2026-12-21.md >plan.md
for f in frame source_metadata;do show results/wallaby_dr2h_paper2_frame/$f.csv >${f#source_}.csv;done
show tools/rar_m12_transfer.py |sed '/^check()$/,$d' >kernels.py
show results/rar_m12_shapes_1799010/profiles.csv >aligned.csv
for f in discs.npz grid.csv;do show results/rar_m12_discs_1798997/$f >$f;done
for i in 0 1; do
    p=results/rar_fire_m12_1798940_$i
    show "$p/host.json" >host$i.json
    show "$p/cyl.npz" >cyl$i.npz
    show "$p/enclosed.npz" >enclosed$i.npz
done
export PYTHONPATH="$out:$out/provenance/tools" MPLCONFIGDIR="$out/.mpl"
d=$base/rar_m12_spectra_1799054
for f in artifacts.sha256 templates.sha256;do cmp "$d/$f" <(show results/rar_m12_spectra_1799054/$f);done
(cd "$d";sha256sum --strict --status -c templates.sha256 artifacts.sha256)
cmp "$d/task.py" <(show tools/rar_m12_spectra.py)
sed '/^templates,labels,checks =/,$d' "$d/task.py" >synth.py
cp "$d"/{templates.npz,labels.csv} .
show results/rar_m12_power_1799065/rates.csv >rates.csv
show results/rar_m12_power_1799065/artifacts.sha256 |grep '  rates.csv$'|sha256sum --strict --status -c -
sha256sum plan.md *.py *.txt job.sbatch *.csv *.npz *.json source.sha256 provenance/tools/*.py >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M12_TILT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt sensitivity.csv report.json >artifacts.sha256
echo M12_TILT_VERIFIED >COMPLETE
