#!/bin/bash
# Restore compact inputs only. Do not read or rebuild hydrodynamic snapshots.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
(cd "$here" && sha256sum --strict --status -c bundle.sha256)
rev=$(cat "$here/revision.txt")
[[ "$rev" =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
mkdir "$1"
cd "$1"
cp "$here"/{job.sbatch,revision.txt,policy.txt,inputs.sha256,artifacts.sha256,parents.sha256,validation.txt,gravity.json} .
for f in g451_plane_gravity ramses_snapshot_units test_g451_plane_gravity zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
show results/g451_background_acceleration_20270101/relative_gravity.json >reference.json
for s in step621 z39; do
    id=1890162
    if [[ "$s" == z39 ]]; then id=1923299; fi
    mkdir "$s"
    for m in l q; do gzip -dc "$here/$s/$m.info.gz" >"$s/$m.info"; done
    show "results/g451_plane_scan_1924027/measured/$s/samples.npz" >"$s/samples.npz"
    for file in report.json measurements.json snapshots.txt; do
        show "results/g451_pair_update_$id/$file" >"$s/$file"
    done
done
sha256sum --strict --status -c artifacts.sha256 inputs.sha256
echo "Verified inputs in $PWD"
