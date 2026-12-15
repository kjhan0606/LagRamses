#!/bin/bash
#SBATCH --job-name=rar-qeightwide
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_eightwide_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_eightwide_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
root=$base/runs/qumond_l8_wide_from_1756061
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_eightwide.sbatch")
(cd "$parent"
 grep -Fxq QUMOND_FRESH_COMPLETE COMPLETE
 echo '854bfb539a92a8b857fe00674f634d30bf9523d07abcfdc0ccd2796cfe0de968  results.sha256' | sha256sum -c --status
 sha256sum -c --status results.sha256 inputs.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 17179869184
cd "$root"
mkdir execution
trap 'if [[ ! -f COMPLETE ]];then touch REVIEW_REQUIRED;fi' EXIT
echo '07dbe8f9b153cafdacb08a830ad4a14607da6c5eb65f60c5e99b4c1fe778ce5f  l8/seed/effective.nml' | sha256sum -c --status
cp "$0" job.sbatch
cp "$parent"/{ramses_final3d,revisions.txt} .
echo '4c027c08225885f8444c2d94a0153883601e404b72cb63498fd8b67e6fad5411  ramses_final3d' | sha256sum -c --status
exe=$root/ramses_final3d
echo "eightwide=$1 $SLURM_JOB_ID" >> revisions.txt
git -C "$repo" show "$1:provenance/tools/qumond_liveeight.py" > prepare.py
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -EB prepare.py "$parent"
old=$base/runs/qumond_l8_from_1755941
(cd "$old"; echo '09ebe51b65b0d00abb7f00ce2f344f60723e4c69b1b21ae6c44efa8dfb07c333  inputs.sha256'|sha256sum -c --status; sha256sum -c --status inputs.sha256)
for field in l8/ic*/ic_* l8/ssp/* l8/seed/effective.nml ramses_final3d; do
    if [[ $field != l8/ic7/ic_refmap ]]; then cmp "$field" "$old/$field"; fi
done
/home/kjhan/miniconda3/bin/python -EB - <<'PY'
from pathlib import Path
import numpy as np
p=Path('l8/ic7/ic_refmap')
b=p.read_bytes()
z=np.frombuffer(b,dtype='<f4',offset=56).reshape(128,128**2+2)[:,1:-1].reshape((128,)*3)
assert z.sum()==1000 and (z[63:73,63:73,63:73]==1).all()
# GRAFIC plane order is z,y,x. Keep the two z faces as controls.
out=bytearray(b)
v=np.frombuffer(out,dtype='<f4',offset=56).reshape(128,128**2+2)[:,1:-1].reshape((128,)*3)
v[63:73,62:74,62:74]=1
assert v.sum()==1440 and np.count_nonzero(v!=z)==440
p.write_bytes(out)
PY
echo "One fixed hierarchy L3-L8, 8 steps, z49, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. Zero dumps/backups and dump bytes. free_bytes=$free" > output_policy.txt
printf '%s\n' "$root"/l8/seed/effective.nml >> output_policy.txt
sha256sum l*/ic*/ic_* l*/ssp/* l*/seed/effective.nml ramses_final3d job.sbatch revisions.txt prepare.py output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1
unset RAR_QUMOND_EMPTY_PIC RAR_QUMOND_COMPOSITE_REGRID RAR_NATIVE_SINK_CLOUD_WIDTH RAR_NATIVE_PARTICLE_CLOUD_WIDTH
unset RAR_QUMOND_COMPOSITE_OPERATOR RAR_QUMOND_COMPOSITE_SOLVER RAR_QUMOND_COMPOSITE_CONTINUUM
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1 RAR_QUMOND_EVOLVE_DT=0.05
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 RAR_SINK_SITE_LEDGER=1
export RAR_QUMOND_FRESH_SINK=1
for lev in 8;do
    folder=$root/l$lev
    name=l$lev/seed
    test ! -e "$name/ic_sink"
    sha256sum -c --status inputs.sha256
    export PHASE0_YIELD_TABLE="$folder/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$folder/ssp/snia_effective_ssp_runtime.nml"
    (cd "$name" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    log=$name/run.log
    for marker in "Run completed" RAR_QUMOND_SSP_CLOCK_V1 RAR_NATIVE_SINK_INVENTORY_V1 RAR_NATIVE_SINK_SOURCE_V1 "IC/namelist omega_b consistent"; do
        grep -Fq "$marker" "$log"
    done
    grep -Eq "RAR_COMPOSITE_MODEL_V1[[:space:]]+T[[:space:]]+0" "$log"
    if grep -Eiq '\*\*\* DIAG|failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling|\b(nan|infinity)\b' "$log";then exit 1;fi
    test -z "$(find "$name" -maxdepth 2 \( -name 'output_*' -o -name 'backup_*' -o -name '*.h5' \) -print -quit)"
    grep -Eq "Level +$lev has +[1-9]" "$log"
    test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 "$log")" = 8
    grep -Eq 'Level +8 has +1440 grids' "$log"
    test -s "$name/composite_epoch_00016_leaf.tsv"
    sha256sum "$log" "$name"/*.tsv > "l$lev/tables.sha256"
done
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 l8/tables.sha256 > results.sha256
echo EIGHTWIDE_EXECUTED > COMPLETE
