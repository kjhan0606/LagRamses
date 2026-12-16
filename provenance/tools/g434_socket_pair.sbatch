#!/bin/bash
#SBATCH --job-name=rar-g434-socket-pair
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-socket=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=01:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_socket_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_socket_pair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
tool=provenance/tools/g434_socket_pair.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$tool")
free=$(df -B1 --output=avail "$base/analysis" | tail -1)
test "$free" -gt 2147483648
out=$base/analysis/g434_socket_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/g434_zoom_cooling_epoch.sbatch" > replay.sbatch
lscpu > lscpu.txt
probe() {
    srun --nodes=1 --ntasks=16 --cpu-bind=cores --distribution="$1" \
        bash -c 'cpu=$(awk "/^Cpus_allowed_list:/ {print \$2}" /proc/self/status)
                 [[ "$cpu" =~ ^[0-9]+$ ]] || exit 33
                 printf "%s %s %s\n" "$SLURM_PROCID" "$cpu" "$(cat "/sys/devices/system/cpu/cpu$cpu/topology/physical_package_id")"'
}
probe block:block | sort -nk1 > packed.probe.tsv
probe block:cyclic | sort -nk1 > split.probe.tsv
check_binding() {
    local table=$1 expected=$2
    test "$(wc -l < "$table")" -eq 16
    test "$(cut -d' ' -f2 "$table" | sort -u | wc -l)" -eq 16
    test "$(cut -d' ' -f3 "$table" | sort | uniq -c | awk '{print $1}' | paste -sd, -)" = "$expected"
}
check_binding packed.probe.tsv 16
check_binding split.probe.tsv 8,8
for placement in packed split; do
    bash "$out/replay.sbatch" "$rev" "$placement"
    (cd "$placement"; grep -Fxq G434_ZOOM_COOLING_EPOCH_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    awk '/^RAR_CPU_PLACEMENT / {print $2, $3, $4}' "$placement"/rank_*.log | sort -nk1 > "$placement.actual.tsv"
    cmp "$placement.probe.tsv" "$placement.actual.tsv"
done
cmp packed/summary.json split/summary.json
cmp packed/thermal.json split/thermal.json
/home/kjhan/miniconda3/bin/python -sB - <<'PY' > timing.json
import json
from pathlib import Path

wall = {name: float(Path(f"{name}/timing.txt").read_text().split("elapsed_seconds=")[-1])
        for name in ("packed", "split")}
print(json.dumps(dict(seconds=wall, split_time_over_packed=wall["split"]/wall["packed"]), indent=2))
PY
sha256sum job.sbatch replay.sbatch revision.txt lscpu.txt *.tsv timing.json \
    {packed,split}/artifacts.sha256 > artifacts.sha256
printf 'G434_PACKED_SPLIT_SOCKET_VERIFIED\n' > COMPLETE
