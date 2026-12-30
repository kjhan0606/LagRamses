#!/bin/bash
# Resolve the unmodified checker sources from the recorded revision.
set -euo pipefail
cd "$(dirname "$0")"
pin=$(cat revision.txt)
[[ $pin =~ ^[0-9a-f]{40}$ ]]
while read -r hash path;do
    case "$path" in
        hilbert.f90) src=patch/cuRamses/$path ;;
        check_*.py) src=tests/$path ;;
        *.py) src=provenance/tools/$path ;;
        *) echo "$hash  $path" | sha256sum --strict --status -c -
           continue ;;
    esac
    git show "$pin:$src" | sha256sum | grep -Fqx "$hash  -"
done <grammar.sha256
echo "All entries in Grammar's manifest match $pin and the archived measurements."
