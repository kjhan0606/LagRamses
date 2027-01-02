#!/bin/bash
# From this directory use bash audit.sh >verified.txt with read access to the original GPFS files.
set -euo pipefail
base=/gpfs/kjhan/RAR_QUMOND
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
l=lcdm_peak_l13_ic_1772684
q=qumond_peak_l13_ic_1768731
p=qumond_peak_l13_checkpoint_1772707
for d in "$l" "$q";do
    ic=$base/initial_conditions/$d
    cmp "../$d/artifacts.sha256" "$ic/artifacts.sha256"
    (cd "$ic"; sha256sum --strict --quiet -c artifacts.sha256)
    printf "Checked %s files from %s\n" "$(wc -l <"$ic/artifacts.sha256")" "$d"
done
cmp <(grep '  zoom/g434/wnoise_' "../$l/artifacts.sha256") <(grep '  zoom/g434/wnoise_' "../$q/artifacts.sha256")
for i in $(seq 8 13);do
    printf -v file 'zoom/g434/wnoise_%04d.bin' "$i"
    grep -F "  $file" "../$q/artifacts.sha256"
    printf -v mask 'zoom/ics/level_%03d/ic_refmap' "$i"
    # The GRAFIC headers differ in the background cosmology.
    cmp -i 56 "$base/initial_conditions/$l/$mask" "$base/initial_conditions/$q/$mask"
    echo "Matched mask payload for $mask"
done
cmp "../$p/checkpoint.sha256" "$base/runs/$p/checkpoint.sha256"
(cd "$base/runs/$p"; sha256sum --strict --quiet -c checkpoint.sha256)
cat "$base/runs/$p/COMPLETE"
stat --format='Bytes in first checkpoint %s' "$base/runs/$p/output_00001/data_00001.h5"
