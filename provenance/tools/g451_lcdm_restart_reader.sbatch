#!/bin/bash
#SBATCH --job-name=rar-g451-lcdm-restart-reader
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_lcdm_restart_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_lcdm_restart_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 8 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_lcdm_restart_reader.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*1024**3 ))

original=$base/builds/peak_morton_1791971
capped=$base/builds/g451_capped_reader_l_1911552
live=$base/builds/g451_live_reader_l_1897471
fixture=$base/runs/peak_l_p3r_AddKbgNh
out=$base/builds/g451_lcdm_restart_reader_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
cat >parents.sha256 <<EOF
82461fbe32bcca09b2cf56af66791962c61a8ff4403edb8c826e6eba75b01bcb  $capped/artifacts.sha256
96f60dc908550f0553208198c626593bcdf40530f198172392d57c1611f16219  $live/artifacts.sha256
964f6642e30f65788fda3c0b3843909f726dbe3b38bd4f26c925eb161c8735a3  $fixture/inputs.sha256
0525ae3d08493f4c1522d73470a5013429b5145909007f731d0763fa65e1c630  $fixture/continuous/output_00001/data_00001.h5
8ff144536feb08b809f63e65a24e5db7948f26a4c67564eb68336bba34265f5d  $fixture/continuous/output_00001/info_00001.txt
4c6c082777c7b0bde8dc2c516b63ee34e99d63865af3481067242525da9220a3  $fixture/continuous/output_00001/header_00001.txt
3737c7bac6c62bea048cb5e0c11766a382c0f2772aa9c48b07807f404a721b6a  $fixture/continuous/output_00001/COMPLETE
2f0ce9fa407a3883628ca0738e0f011086a4f4d60e4d3aa56e545d1213691885  $fixture/continuous/output_00001/POISSON_PHI_VALID
EOF
sha256sum --strict --status -c parents.sha256
(cd "$capped"; sha256sum --strict --status -c artifacts.sha256 binary.sha256 unchanged.sha256 parent.sha256)
(cd "$live"; sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256)
(cd "$fixture"; sha256sum --strict --status -c inputs.sha256)
cmp "$capped/source/bin/restore_hdf5.o" "$original/source/bin/restore_hdf5.o"
cmp "$capped/link.txt" "$live/link.txt"

mkdir -p source/bin source/patch/lagRamses probe/output_00001
cp "$capped/source/bin/"*.{o,mod} source/bin/
cp "$original/source/patch/lagRamses/"{amr_index.h,rar_popiii*.inc} source/patch/lagRamses/
cp "$original/source/patch/lagRamses/restore_hdf5.f90" original.f90
corrected=7e1cb8e8f0022769f1cfdd8f1fdaf98866e50423
git -C "$repo" show "$corrected:patch/lagRamses/restore_hdf5.f90" >corrected.f90
cmp corrected.f90 "$live/source/patch/lagRamses/restore_hdf5.f90"
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -IsB "$@"; }
py - >source/patch/lagRamses/restore_hdf5.f90 <<'PY'
from pathlib import Path

old = Path("original.f90").read_text()
corrected = Path("corrected.f90").read_text()
marker = "  if(myid==1) write(*,*) 'HDF5 particle restore done.'\n"
first = "#ifdef RAR_POPIII_L_MPI\n  ! output_header subtracts nDM"
assert old.count(marker) == corrected.count(marker) == corrected.count(first) == 1
assert "RAR_LCDM_RESTORED_DM_V1" not in old
block = corrected.split(first, 1)[1].split(marker, 1)[0]
assert block.endswith("#endif\n") and block.count("RAR_LCDM_RESTORED_DM_V1") == 1
print(old.replace(marker, first + block + marker), end="")
PY
grep -vF '  source/bin/restore_hdf5.o' "$capped/unchanged.sha256" >unchanged.sha256
grep -F '  source/bin/init_refine.o' "$capped/binary.sha256" >>unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
cp "$live/compile.txt" compile.txt
cp "$capped/link.txt" link.txt
test "$(wc -l <compile.txt)" = 1
test "$(wc -l <link.txt)" = 1
grep -Fq -- '-DRAR_POPIII_L_MPI' compile.txt
grep -Fq -- '-o restore_hdf5.o' compile.txt
read -ra compile <compile.txt
read -ra link <link.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$capped/compiler.txt"
cmp compiler.txt "$live/compiler.txt"
(cd source/bin; "${compile[@]}"; "${link[@]}") >build.log 2>&1
for marker in RAR_LCDM_RESTORED_DM_V1 RAR_GRAFIC_INIT_REFMAP_V1 RAR_SONIC_SLOPE_V1; do
    LC_ALL=C grep -aqF "$marker" source/bin/ramses_final3d
done
sha256sum --strict --status -c unchanged.sha256
printf '%s\n' '969036f817f05fcab4a4955650536abaa83a9c3dec3da7cc575aafdbbedc81a9  ramses_final3d' >baseline.sha256

for input in ic3 ic4 ssp; do ln -s "$fixture/$input" .; done
for input in COMPLETE POISSON_PHI_VALID data_00001.h5 header_00001.txt info_00001.txt; do
    ln -s "$fixture/continuous/output_00001/$input" "probe/output_00001/$input"
done
py - "$fixture/resume/effective.nml" >probe/effective.nml <<'PY'
from pathlib import Path
import re
import sys

deck = Path(sys.argv[1]).read_text()
for name, value in dict(nstepmax=3, noutput=1, aout="1.1", tout="1.0d100").items():
    deck, matches = re.subn(rf"(?m)^(\s*{name}\s*=)[^\n]+$", rf"\g<1>{value}", deck)
    assert matches == 1
for required in ("nrestart=1", "foutput=1000000000", "fbackup=1000000000", "hydro=.true.",
                 "pic=.true.", "poisson=.true.", "use_mond=.false.", "use_fftw=.true.",
                 "abort_on_mg_nonconvergence=.true."):
    assert required in {line.strip() for line in deck.splitlines()}, required
print(deck, end="")
PY
cat >policy.txt <<EOF
One-update CDM restart validation from the original compact native checkpoint at step 2.
Effective input $out/probe/effective.nml
One dummy output at a=1.1, nstepmax=3, foutput=fbackup=1000000000.
Expected zero new dumps and zero backups. Free bytes $free.
EOF
cat policy.txt
(cd probe
 source "$fixture/runtime.sh"
 export RAR_HDF5_PRESERVE_HILBERT=1
 srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ../source/bin/ramses_final3d effective.nml </dev/null
 shopt -s nullglob
 snapshots=(output_[0-9]*); backups=(backup_*); logs=(rank_*.log)
 [[ ${snapshots[*]} == output_00001 && ${#backups[@]} == 0 && ${#logs[@]} == 8 ]]
 grep -Eq 'RAR_LCDM_RESTORED_DM_V1 +960 *$' rank_0.log
 grep -Fq 'saved Hilbert ownership' rank_0.log
 grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log
 grep -Fq 'Run completed' rank_0.log
 test "$(grep -Fc 'Time elapsed since last coarse step:' rank_0.log)" = 1
 if grep -Eiq 'FATAL:|ERROR:|failed to converge|did not converge|NaN/Inf detected|MPI_ABORT' "${logs[@]}"; then exit 1; fi)
sha256sum --strict --status -c parents.sha256 unchanged.sha256
sha256sum source/bin/{restore_hdf5.o,ramses_final3d} >binary.sha256
sha256sum job.sbatch revision.txt parents.sha256 baseline.sha256 binary.sha256 unchanged.sha256 \
    original.f90 corrected.f90 source/patch/lagRamses/* compile.txt link.txt compiler.txt build.log \
    policy.txt probe/effective.nml probe/rank_*.log >artifacts.sha256
echo G451_LCDM_RESTART_READER_VERIFIED >COMPLETE
