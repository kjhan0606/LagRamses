#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
SOURCE_ROOT=$(cd -- "$SCRIPT_DIR/../.." && pwd)
TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT
cd -- "$TMP_DIR"

# Build the real production scatter body with the deterministic fixture.
# mpif90 defaults to GNU Fortran on Grammar; callers may override MPIFC.
MPIFC=${MPIFC:-mpif90}
MPIEXEC=${MPIEXEC:-mpirun}
gfortran -cpp -E -DNDIM=3 -I "$SOURCE_ROOT/patch/lagRamses" \
  "$SOURCE_ROOT/patch/cuRamses/sidm_scatter.f90" > scatter_preprocessed.f90
python3 - <<'PY'
from pathlib import Path
import re
source = Path('scatter_preprocessed.f90').read_text()
matches = re.findall(r'^subroutine sub_sidm_scatter\b.*?^end subroutine sub_sidm_scatter\s*$',
                     source, re.IGNORECASE | re.MULTILINE | re.DOTALL)
if len(matches) != 1:
    raise SystemExit('could not isolate exactly one production scatter routine')
Path('scatter_routine.f90').write_text(matches[0] + '\n')
PY
"$MPIFC" -cpp -DNDIM=3 -ffree-line-length-none -fcheck=all \
  -ffpe-trap=invalid,zero,overflow -J "$TMP_DIR" -I "$TMP_DIR" \
  "$SCRIPT_DIR/test_sidm_production_pairing.f90" \
  "$SOURCE_ROOT/patch/cuRamses/sidm_cell_geometry.f90" \
  "$SOURCE_ROOT/patch/cuRamses/sidm_estimator.f90" \
  "$SOURCE_ROOT/patch/cuRamses/sidm_angular.f90" \
  scatter_routine.f90 -o ./test_sidm_production_pairing

set +e
timeout --signal=TERM --kill-after=5s 30s "$MPIEXEC" -n 2 \
  ./test_sidm_production_pairing mpi_unequal > mpi.log 2>&1
status=$?
set -e
if [[ $status -eq 0 || $status -eq 124 || $status -eq 137 ]]; then
  cat mpi.log >&2
  echo "MPI unequal-mass guard did not terminate cleanly: status=$status" >&2
  exit 1
fi
for rank in 0 1; do
  if ! grep -Fq "MPI_WEIGHT_GUARD_READY_RANK=$rank" mpi.log; then
    cat mpi.log >&2
    echo "MPI rank $rank did not reach the fixture" >&2
    exit 1
  fi
done
if ! grep -Fq 'ERROR: SIDM pair requires finite, positive, equal macro masses: rank=2' mpi.log; then
  cat mpi.log >&2
  echo 'MPI fixture failed for a reason other than the unequal pair' >&2
  exit 1
fi
cat mpi.log
echo 'MPI unequal pair on one rank aborted the complete two-rank job'
