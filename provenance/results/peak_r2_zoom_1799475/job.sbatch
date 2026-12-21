#!/bin/bash
#SBATCH --job-name=rar-r2-ic
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_zoom_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_zoom_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_r2_zoom.sbatch")
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
budget=34359738368
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt $((2*budget))
root=$base/peak_r2_zoom_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "z99 100 Mpc/h L8-L11 for the second QUMOND peak. No snapshots or backups. Budget=$budget free=$free" > output_policy.txt
ln -s "$base/peak_reference_ic_1781020" parent
ln -s "$base/../runs/peak_tag9_q_SPVcu8Qf" tag_q
ln -s "$base/../runs/peak_tag9_l_ZtGjSYj6" tag_l
show(){ git -C "$repo" show "$rev:provenance/$1"; }
show results/peak_tag9_l_1798849/origin.json >origin.json
show results/peak_z9_supply_1797755/summary.json >supply.json
show peak_r2_zoom_plan_2026-12-21.md >plan.md
cmp tag_l/origin.json origin.json
cmp parent/artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/artifacts.sha256")
echo "841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f  $binary" | sha256sum --strict --status -c -
mkdir template
for b in q l; do
    git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/$b/work/music.conf" > "template/$b.conf"
done
(cd parent;grep -Fxq PAIRED_REFERENCE_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for name in peak_r2_zoom peak_reference_zoom lcdm_g434_trace_density;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
mkdir -p {q,l}/work
for key in q l;do
    cmp "parent/$key/ics/level_008/ic_deltab" "tag_$key/ic8/ic_deltab"
    cp "parent/$key/transfer_z99.dat" "$key/"
done
unset PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python3
"$py" -sB peak_r2_zoom.py prepare
sha256sum template/*.conf *.py job.sbatch revision.txt output_policy.txt plan.md origin.json supply.json tag_?/ic8/ic_pvar_00013 parent/{inputs.sha256,artifacts.sha256,wnoise_0008.bin,comparison.json} {q,l}/{transfer_z99.dat,work/music.conf} "$binary" > inputs.sha256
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
sha256sum storage_bytes.txt job.sbatch revision.txt output_policy.txt inputs.sha256 products.sha256 origin.json supply.json plan.md {q,l}/work/music.conf > artifacts.sha256
echo PAIRED_R2_L11_GENERATED > COMPLETE
