#!/bin/bash
# Both callers use a newly created job directory and a Git archive.
set -Eeuo pipefail
base=$1
ic=$2
archive=$3
root=$PWD
tools=$root/provenance/tools
echo "1da0fcbca1c362bd7c820d1eeea85b0025dc57a2065d5918da48fc1a56aa31f3  $archive/reader_1746923/selected_inputs.sha256" | sha256sum -c --status
echo "20214427860cfe7d6eedee6456185441fd76142d21a85b8bdbf38968eed883b4  $archive/measured/geometry_z99.json" | sha256sum -c --status
# Test the raw periodic field registration once, independently of MPI redistribution.
grep -E '  ics/level_008/ic_(deltab|posc[xyz]|vel[cb][xyz])$' \
    "$archive/reader_1746923/selected_inputs.sha256" > registration.sha256
test "$(wc -l < registration.sha256)" -eq 10
(cd "$ic" && sha256sum -c --status "$root/registration.sha256")
parent=$base/runs/lcdm_z0_parent_direct_1271100
test "$(realpath "$parent/ic")" = "$base/initial_conditions/dmo_parent_z49_n256_1269226/ics/level_008"
echo "0ef2082836a15fd890f6c3893cfb9780402eb3a7eebc6c45447703bd889b8494  $parent/ic_artifacts.sha256" | sha256sum -c --status
sed -n 's|  [.]/ics/level_008/\(ic_posc[xyz]\)$|  \1|p' "$parent/ic_artifacts.sha256" > dmo.sha256
test "$(wc -l < dmo.sha256)" -eq 3
(cd "$parent/ic" && sha256sum -c --status "$root/dmo.sha256")
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python3 -EB "$tools/lcdm_g434_registration.py" "$ic" \
    "$parent/ic" "$archive/measured/geometry_z99.json" > registration.json
(cd "$parent/ic" && sha256sum -c --status "$root/dmo.sha256")
(cd "$ic" && sha256sum -c --status "$root/registration.sha256")
