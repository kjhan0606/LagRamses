#!/bin/bash
#SBATCH --job-name=rar-vel-series
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=05:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_velocity_series_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_velocity_series_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_velocity_series.sbatch")
branch=$2
reader=$base/analysis/astra_velocity_reader_$3
swap=$base/analysis/astra_velocity_prepare_1782422
q=$base/runs/peak_dual_series_1782177
case $branch in
 q) ref=$q;marker=REFERENCE_SERIES_VERIFIED;mond=.true.;audit=peak_dual_series ;;
 n) ref=$base/runs/peak_dual_newton_1782256;marker=REFERENCE_NEWTON_VERIFIED;mond=.false.;audit=peak_dual_newton ;;
 *) exit 2;;
esac
root=$base/runs/astra_velocity_${branch}_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "Failed at $LINENO" >&2' ERR
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$branch" > branch.txt
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 137438953472
echo "Velocity-only baryonic $branch diagnostic. $root/effective.nml step 8 HDF5 only, noutput=1 aout=1.1 tout=1e100 foutput=8 fbackup=1e9. Estimate 12-16 GiB each. Pair budget 64 GiB with 128 GiB available, free=$free." > output_policy.txt
(cd "$reader";grep -Fxq MATCHED_INITIAL_LEAVES_VERIFIED COMPLETE
 echo "077917592a5e9ba4885ad13f8926b5b4997426c0163a30de53936ad7addc16dd  artifacts.sha256"|sha256sum --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 reader.sha256)
(cd "$swap";grep -Fxq MATCHED_VELOCITY_SWAP_READY COMPLETE
 echo 'c69e127b700df51a97dddda1d83c871592430fbbe9a3b1fbe205f7338f7d13c5  artifacts.sha256'|sha256sum --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
(cd "$base/analysis/peak_velocity_faces_1782426";grep -Fxq 'VELOCITY_FACES_VERIFIED calibrated' COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$q";grep -Fxq REFERENCE_SERIES_VERIFIED COMPLETE
 echo '0ae81fe43381a5531d1337ee0d836f9979a4dabeb1ce17f1ca8dbb4c30c37ba7  inputs.sha256'|sha256sum --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$ref";grep -Fxq "$marker" COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- "$ref" 16
sed "s/^ use_mond=.true.$/ use_mond=$mond/" "$q/effective.nml"|cmp - "$ref/effective.nml"
cmp "$q/ramses_final3d" "$ref/ramses_final3d"
cmp "$q/baseline.json" "$ref/baseline.json"
cp "$ref"/{effective.nml,ramses_final3d,baseline.json,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
cp "$q/parent.log" .
cp "$q/summary.json" qumond.json
cp "$swap/swap.json" .
for k in ic{8..14};do
 ln -s "$swap/$k" .
 for f in "$k"/ic_*;do
   cmp "$q/$f" "$ref/$f"
   case $f in */ic_velb[xyz]) ;; *) cmp "$q/$f" "$f";; esac
 done
done
ln -s "$q/ssp" .
for key in nrestart=0 nstepmax=9 noutput=1 aout=1.1 tout=1.0d100 foutput=8 fbackup=1000000000 \
 hydro=.true. use_mond=$mond sink=.true. agn=.true. metal=.true. rt=.false. dust_mass_enabled=.false. \
 rar_composite_birth=.true. rar_birth_level=14 rar_birth_cut=0.5 cooling=.true. cooling_varmax=4.0d0;do
 grep -Fxq "$key" <(sed 's/^ *//' effective.nml)
done
for f in peak_dual_series peak_dual_newton astra_velocity_swap lcdm_g205_spatial_refinement_z49;do
 git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
cmp "$ref/audit.py" "$audit.py"
sha256sum job.sbatch revision.txt branch.txt effective.nml output_policy.txt baseline.json qumond.json parent.log swap.json ramses_final3d *.py ic*/ic_* ssp/* "$reader/artifacts.sha256" "$ref/full.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=14

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_SECANT_GUESS=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . 16
shopt -s nullglob
outputs=(output_*[0-9]); backups=(backup_*)
test "${#outputs[@]}" = 1
test "${#backups[@]}" = 0
grep -Fxq 00001 output_00001/COMPLETE
env -u LD_LIBRARY_PATH "$py" -sB "$audit.py" > summary.json
env -u LD_LIBRARY_PATH "$py" -sB - "$ref" <<'PY' > matched.json
import json,sys
import numpy as np
from pathlib import Path
from check_qumond_cosmo_step import records
from astra_velocity_swap import verify
ref=Path(sys.argv[1])
runs=[ref,Path('.')]
pair=[json.loads((d/'summary.json').read_text()) for d in runs]
np.testing.assert_allclose(pair[0]['aexp'],pair[1]['aexp'],rtol=1e-12,atol=0)
assert pair[0]['checkpoint_step']==pair[1]['checkpoint_step']==8
assert abs(pair[1]['aexp'][7]-.01007596192292711)<1.e-13
forces=[]
for d in runs:
    verify(d/'output_00001/data_00001.h5')
    log=(d/'rank_0.log').read_text()
    assert 'RAR_QUMOND_SECANT_GUESS_V1' in log
    for lev in range(8,15):
        for k in ('deltab','velbx','velby','velbz'):
            assert f'Reading file ic{lev}/ic_{k}' in log
    forces.append(records(log,'RAR_QUMOND_PUBLICATION_V1',10)[0])
np.testing.assert_allclose(forces[0][[0,1,2,9]],forces[1][[0,1,2,9]],rtol=5e-8,atol=0)
print(json.dumps(dict(initial_publications=[x.tolist() for x in forces],ref=str(ref)),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 34359738368
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >full.sha256
sha256sum inputs.sha256 timing.txt full.sha256 summary.json matched.json >artifacts.sha256
echo "SWAPPED_VELOCITY_VERIFIED $branch" > COMPLETE
