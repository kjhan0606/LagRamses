#!/bin/bash
# Validate the archived run independently, leaving the failed batch record intact.
set -euo pipefail
cd /gpfs/kjhan/RAR_QUMOND/runs/dwarf_reader_1755035
test -f FAILED && test ! -e COMPLETE
echo 'afd06964479049cf8253d954ff058c3a760d24625ec17a3fc65f529420647602  inputs.sha256' | sha256sum -c -
echo '15c336d85987a1e748497056db2e86cef0e9aa98055a1a723c219882069303d7  run.log' | sha256sum -c -
sha256sum -c inputs.sha256
for marker in 'Run completed' 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'Morton hash: ALL CHECKS PASSED'; do
    grep -Fq "$marker" run.log
done
for pattern in 'Level +9 has +16777216 grids' 'n1= *512 n2= *512 n3= *512' 'npart= *134217728 ' 'Level= *9 FFT direct solve DONE' 'Main step= *1 mcons= *0.00E\+00' 'Fine step= *0 .*a= *2.000E-02'; do
    grep -E "$pattern" run.log
done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|\bNaN\b|\bInf\b|segmentation fault' run.log; then exit 1; fi
test -f output_policy.txt
test ! -L output_policy.txt
for item in output_* backup_* *.h5 *.hdf5; do
    if [[ "$item" != output_policy.txt && ( -e "$item" || -L "$item" ) ]]; then
        echo "Unexpected dump or backup: $item" >&2
        exit 1
    fi
done
echo DWARF_READER_REVALIDATED
