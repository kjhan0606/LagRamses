#!/bin/bash
#SBATCH --job-name=rar-qpp-L14
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_zoom_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_zoom_%j.err
set -Eeuo pipefail
module purge
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
rev=$1
site=q_PP
last=14
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_zoom.sbatch")
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
budget=34359738368
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt $((2*budget))
root=$base/peak_qpp_zoom_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "z99 100 Mpc/h L8-L14 reference pair for q_PP. No snapshots or backups. Budget=$budget free=$free" > output_policy.txt
ln -s "$base/peak_reference_ic_1781020" parent
ln -s "$base/peak_pilot_zoom_1775420" prior
cmp parent/artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/artifacts.sha256")
echo '68dd625038189a9b16836e58688b6755d182b4a1ded11ca444d5a52521eb23fd  prior/artifacts.sha256' | sha256sum --strict --status -c -
echo "841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f  $binary" | sha256sum --strict --status -c -
mkdir template
for b in q l; do
    git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/$b/work/music.conf" > "template/$b.conf"
done
(cd parent;grep -Fxq PAIRED_REFERENCE_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd prior;grep -Fxq PAIRED_ZOOM_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 products.sha256)
cmp parent/wnoise_0008.bin prior/parent/wnoise_0008.bin
cp prior/pilot.tsv .
for name in peak_qpp_zoom peak_reference_zoom peak_pilot_zoom qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra peak_pilot_clearance lcdm_g434_trace_density lcdm_g434_displaced;do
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
"$py" -sB peak_qpp_zoom.py prepare
sha256sum template/*.conf *.py job.sbatch revision.txt output_policy.txt pilot.tsv prior/{artifacts,products}.sha256 parent/{inputs.sha256,artifacts.sha256,wnoise_0008.bin,comparison.json} {q,l}/{transfer_z99.dat,work/music.conf} "$binary" > inputs.sha256
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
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
done
unset LD_LIBRARY_PATH
"$py" -sB peak_pilot_zoom.py verify "$site" "$last" > summary.json 2> measures.txt
"$py" -sB peak_qpp_zoom.py compare > comparison.json
mkdir zoom
for item in l summary.json;do ln -s "../$item" "zoom/$item";done
"$py" -sB peak_pilot_clearance.py q_PP > clearance.json
"$py" -IsB -c 'import json; r,=json.load(open("clearance.json"))["apertures"];assert r["particles"]==8650752 and r["min_spare_layers"]>=1 and r["centre_misses"]==r["cic_misses"]==r["possible_incoming"]==0'
sha256sum --strict --status -c inputs.sha256
"$py" -IsB - "$budget" <<'PY'
from pathlib import Path
import sys
files = [p for pattern in ("*", "?/*", "?/work/*", "?/ics/level_*/*", "template/*") for p in Path(".").glob(pattern) if p.is_file()]
size = sum(p.stat().st_size for p in files)
assert size < int(sys.argv[1])
Path("storage_bytes.txt").write_text(str(size)+"\n")
PY
sha256sum {q,l}/{work/wnoise_*.bin,work/music.conf_log.txt,music.log,ics/level_*/ic_*} > products.sha256
sha256sum storage_bytes.txt job.sbatch revision.txt output_policy.txt inputs.sha256 products.sha256 comparison.json clearance.json summary.json measures.txt pilot.tsv > artifacts.sha256
echo PAIRED_QPP_L14_VERIFIED > COMPLETE
