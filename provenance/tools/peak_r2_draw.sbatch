#!/bin/bash
#SBATCH --job-name=rar-r2-draw
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_draw_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_draw_%j.err
set -Eeuo pipefail
module purge
module load python/3.11
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
rev=$1
last=11
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_r2_draw.sbatch")
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
budget=34359738368
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt $((2*budget))
root=$base/peak_r2_draw_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "z99 100 Mpc/h L8-L11 for the second QUMOND peak. No snapshots or backups. Budget=$budget free=$free" > output_policy.txt
ln -s "$base/peak_reference_ic_1781020" parent
ln -s "$base/peak_r2_zoom_1799475" prior
ln -s "$base/peak_r2_fields_1799585" fields
show(){ git -C "$repo" show "$rev:provenance/$1"; }
show peak_r2_draw_plan_2026-12-21.md >plan.md
show tools/peak_r2_draw.py >task.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
show results/peak_r2_bands_1799709/summary.json >original.json
cmp prior/artifacts.sha256 <(show results/peak_r2_zoom_1799475/artifacts.sha256)
cmp fields/artifacts.sha256 <(show results/peak_r2_fields_1799585/artifacts.sha256)
cmp parent/artifacts.sha256 <(show results/peak_reference_ic_1781020/artifacts.sha256)
(cd prior;test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 products.sha256)
(cd fields;test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 fields.sha256)
(cd parent;test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
echo "841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f  $binary" | sha256sum --strict --status -c -
for b in q l;do
    mkdir -p "$b/work"
    cmp "parent/$b/transfer_z99.dat" "prior/$b/transfer_z99.dat"
    cp "parent/$b/transfer_z99.dat" "$b/"
    sed -e 's/^seed\[9\] = 20261164$/seed[9] = 2026122109/' \
        -e 's/^seed\[10\] = 20261165$/seed[10] = 2026122110/' \
        -e 's/^seed\[11\] = 20261166$/seed[11] = 2026122111/' "prior/$b/work/music.conf" >"$b/work/music.conf"
    for level in 9 10 11;do grep -Fxq "seed[$level] = $(printf '20261221%02d' "$level")" "$b/work/music.conf";done
done
unset PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python3
sha256sum *.py job.sbatch revision.txt output_policy.txt plan.md original.json {prior,fields,parent}/artifacts.sha256 parent/normalization.json {q,l}/{transfer_z99.dat,work/music.conf} "$binary" > inputs.sha256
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
cmp prior/q/work/wnoise_0008.bin q/work/wnoise_0008.bin
for lev in 0009 0010 0011;do
    cmp -s "prior/q/work/wnoise_$lev.bin" "q/work/wnoise_$lev.bin" && exit 1
    test $? -eq 1
done
"$py" -sB task.py >summary.json
sha256sum storage_bytes.txt job.sbatch revision.txt output_policy.txt inputs.sha256 products.sha256 original.json summary.json plan.md {q,l}/work/music.conf >artifacts.sha256
echo PAIRED_R2_DRAW_MEASURED > COMPLETE
