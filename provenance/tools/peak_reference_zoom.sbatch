#!/bin/bash
#SBATCH --job-name=rar-ref-L14
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_zoom_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_zoom_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
rev=$1
site=l_PP
last=14
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_zoom.sbatch")
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
budget=34359738368
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt $((2*budget))
root=$base/peak_reference_zoom_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "z99 100 Mpc/h L8-L14 reference pair for l_PP. No snapshots or backups. Budget=$budget free=$free" > output_policy.txt
ln -s "$base/peak_reference_ic_1781020" parent
ln -s "$base/peak_pilot_l14_1775743" prior
cmp parent/artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/artifacts.sha256")
cmp prior/artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/artifacts.sha256")
(cd parent;grep -Fxq PAIRED_REFERENCE_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd prior;grep -Fxq PAIRED_L14_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 products.sha256)
cmp parent/wnoise_0008.bin prior/parent/wnoise_0008.bin
cp prior/pilot.tsv .
for name in peak_reference_zoom peak_pilot_zoom qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra peak_pilot_clearance lcdm_g434_trace_density lcdm_g434_displaced;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
mkdir -p {q,l}/work
for key in q l;do
    cmp "parent/$key/transfer_z99.dat" "prior/$key/transfer_z99.dat"
    cp "parent/$key/transfer_z99.dat" "$key/"
done
unset PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python3
"$py" -sB peak_reference_zoom.py prepare
sha256sum *.py job.sbatch revision.txt output_policy.txt pilot.tsv prior/{artifacts,products}.sha256 parent/{inputs.sha256,artifacts.sha256,wnoise_0008.bin,comparison.json} {q,l}/{transfer_z99.dat,work/music.conf} "$binary" > inputs.sha256
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
for key in q l;do
    (cd "$key/work"; srun --mpi=pmi2 "$binary" music.conf > ../music.log 2>&1)
    grep -Fq 'Reading compact MUSIC white noise file' "$key/work/music.conf_log.txt"
    grep -Fq 'Input transfer table covers the nonzero Fourier modes' "$key/work/music.conf_log.txt"
    grep -Fq 'Done!' "$key/music.log"
done
for lev in $(seq -f "%03g" 8 "$last");do
    cmp q/work/wnoise_0$lev.bin l/work/wnoise_0$lev.bin
    cmp q/work/wnoise_0$lev.bin prior/q/work/wnoise_0$lev.bin
    for key in q l;do
        for f in "$key/ics/level_$lev"/ic_{pvar_*,refmap};do cmp "$f" "prior/$f";done
    done
done
unset LD_LIBRARY_PATH
"$py" -sB peak_pilot_zoom.py verify "$site" "$last" > summary.json 2> measures.txt
"$py" -sB peak_reference_zoom.py check > comparison.json
mkdir zoom
for item in l summary.json;do ln -s "../$item" "zoom/$item";done
"$py" -sB peak_pilot_clearance.py > clearance.json
"$py" -IsB -c 'import json; r,=json.load(open("clearance.json"))["apertures"];assert r["particles"]==8650752 and r["min_spare_layers"]>=1 and r["centre_misses"]==r["cic_misses"]==r["possible_incoming"]==0'
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . |cut -f1)" -lt "$budget"
sha256sum {q,l}/{work/wnoise_*.bin,work/music.conf_log.txt,music.log,ics/level_*/ic_*} > products.sha256
sha256sum job.sbatch revision.txt output_policy.txt inputs.sha256 products.sha256 comparison.json clearance.json summary.json measures.txt pilot.tsv > artifacts.sha256
echo PAIRED_REFERENCE_L14_VERIFIED > COMPLETE
