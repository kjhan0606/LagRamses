#!/bin/bash
#SBATCH --job-name=rar-g434-lcdm-full-restart
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_fullphysics_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_fullphysics_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?committed runner revision}
mode=${2:?gate or target}
runner=provenance/tools/lcdm_g434_fullphysics_restart.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
parent=$base/runs/lcdm_g434_fullphysics_epoch_1767665
(cd "$parent"; grep -Fxq LCDM_G434_FULLPHYSICS_MATCHED_EPOCH_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
case "$mode" in
  gate) build_id=${3:?completed birth restart build}; steps=6; target=1.1; budget=4294967296; policy='No new output snapshots or backups.';;
  target)
    gate=$base/runs/lcdm_g434_fullphysics_restart_${3:?completed full restart gate}
    (cd "$gate"; grep -Fxq LCDM_G434_FULLPHYSICS_RESTART_GATE_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    test "$(cat "$gate/parent_path.txt")" = "$parent"
    build_id=${5:?completed birth restart build}
    grep -Fxq "$build_id" "$gate/build_id.txt"
    qumond=$base/runs/qumond_g434_sources_${4:?verified QUMOND z66 job}
    (cd "$qumond"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    qoutput=$(awk '$2 ~ /^output_[0-9]+\/data_[0-9]+[.]h5$/ {print substr($2,8,5)}' "$qumond/checkpoint.sha256")
    [[ $qoutput =~ ^[0-9]{5}$ ]]
    qumond_info=$qumond/output_$qoutput/info_$qoutput.txt
    target=$(awk '$1=="aexp" && $2=="=" {printf "%.17g\n",$3}' "$qumond_info")
    awk -v a="$target" 'BEGIN {exit !(a>=0.015 && a<=0.0152)}'
    steps=128; budget=68719476736; policy='One new final HDF5 snapshot, estimated 25 to 35 GB, cap 64 GiB; no backups.';;
  *) exit 2;;
esac
[[ $build_id =~ ^[0-9]+$ ]]
build=$base/builds/lcdm_g434_birth_restart_$build_id
(cd "$build"; grep -Fxq LCDM_BIRTH_RESTART_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
donor=$(cat "$build/donor_path.txt")
cmp "$donor/ramses_final3d" "$parent/ramses_final3d"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$((2*budget))"
root=$base/runs/lcdm_g434_fullphysics_restart_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$parent" > parent_path.txt
printf '%s\n' "$mode" > mode.txt
cp "$parent/executable_revision.txt" .
printf '%s\n' "$build_id" > build_id.txt
cp "$build/revision.txt" restart_patch_revision.txt
cp "$build/ramses_final3d" .
grep '  ramses_final3d$' "$build/artifacts.sha256" | sha256sum --strict --status -c -
for level in 8 9 10 11 12; do ln -s "$parent/ic$level" "ic$level"; done
ln -s "$parent/ssp" ssp
mkdir output_00001
for name in COMPLETE data_00001.h5 info_00001.txt; do ln -s "$parent/output_00001/$name" "output_00001/$name"; done
sed -e 's/^  nrestart=0$/  nrestart=1/' -e "s/^  nstepmax=32$/  nstepmax=$steps/" \
    -e "s/^  aout=0.011511148041794801$/  aout=$target/" \
    -e '/^  outformat=/a\  informat="hdf5"' "$parent/effective.nml" > effective.nml
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'poisson=.true.' 'use_mond=.false.' 'use_fftw=.true.' 'nrestart=1' "nstepmax=$steps" 'noutput=1' "aout=$target" 'match_aout=.true.' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'levelmin=8' 'levelmax=13' 'nsubcycle=12*1' 'abort_on_mg_nonconvergence=.true.' 'sink=.true.' 'sink_AGN=.true.' 'agn=.true.' 'cooling=.true.' 'metal=.true.' 'eps_star=0.01' 'rt=.false.' 'dust_mass_enabled=.false.'; do
    sed 's/^[[:space:]]*//' effective.nml | grep -Fx "$setting" >/dev/null
done
git -C "$repo" show "$rev:provenance/tools/g434_sink_tree_summary.py" > analyze_tree.py
printf '%s\n' 'Continue the full-physics LCDM Group 434 zoom from the verified z86 checkpoint using saved Hilbert ownership.' \
    "effective_namelist=$root/effective.nml noutput=1 aout=$target tout=1e100 foutput=fbackup=1000000000 nstepmax=$steps" \
    "$policy Free bytes=$free; budget bytes=$budget." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt parent_path.txt mode.txt build_id.txt executable_revision.txt restart_patch_revision.txt ramses_final3d effective.nml analyze_tree.py output_policy.txt \
    "$parent/artifacts.sha256" "$parent/inputs.sha256" "$build/artifacts.sha256" > inputs.sha256
if [[ "$mode" == target ]]; then sha256sum "$gate/artifacts.sha256" "$qumond/checkpoint.sha256" "$qumond_info" >> inputs.sha256; fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
export RAR_HDF5_PRESERVE_HILBERT=1
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
for marker in 'HDF5: streaming restore with saved Hilbert ownership' 'HDF5 AMR restore done.' 'HDF5 hydro restore done.' 'HDF5 poisson restore done.' 'HDF5 particle restore done.' 'RAR_BIRTH_TRACER_RESTORED_V1' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'RAR_SINK_TREE_APPEND_REBUILD_V1' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#backups[@]}" = 0
test -L output_00001/data_00001.h5
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B analyze_tree.py . --ranks 8 --expected-cdm 75559226 > tree_summary.json
# Measure the actual saved tracer directly from the HDF5 leaf fields and
# compare it to the native pre-evolution restore receipt.
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - <<'PYTHON' > tracer_restore.json
import h5py,json,re
import numpy as np
from pathlib import Path

with h5py.File('output_00001/data_00001.h5','r') as data:
    box=float(data['header'].attrs['boxlen'].item())
    total=0.
    low=np.inf
    high=-np.inf
    for level in range(8,14):
        key=f'level_{level}'
        if key not in data['hydro']:
            continue
        hydro=data['hydro'][key]
        flags=data['amr'][key]['son_flag']
        for first in range(0,len(flags),524288):
            sl=slice(first,min(first+524288,len(flags)))
            leaf=flags[sl]==0
            mass=hydro['uold_18'][sl][leaf]
            density=hydro['uold_1'][sl][leaf]
            if not len(mass):
                continue
            fractions=mass/density
            if not np.isfinite(fractions).all() or np.any(density<=0):
                raise ValueError('Invalid saved tracer state')
            total+=float(mass.sum())*(box/2.**level)**3
            low=min(low,float(fractions.min()))
            high=max(high,float(fractions.max()))
log=Path('run.log').read_text()
lines=[row.split('RAR_BIRTH_TRACER_RESTORED_V1',1)[1].split() for row in log.splitlines() if 'RAR_BIRTH_TRACER_RESTORED_V1' in row]
if len(lines)!=1 or len(lines[0])!=3:
    raise ValueError('Missing unique native tracer restore receipt')
native=list(map(float,lines[0]))
np.testing.assert_allclose(native,[total,low,high],rtol=1.e-8,atol=1.e-12)
print(json.dumps(dict(saved_tracer_mass=total,saved_fraction_range=[low,high],native=native),indent=2))
PYTHON
products=(tracer_restore.json)
if [[ "$mode" == gate ]]; then
    test "${#outputs[@]}" = 1
    grep -Eq 'Main step=[[:space:]]*6 ' run.log
    marker=LCDM_G434_FULLPHYSICS_RESTART_GATE_VERIFIED
else
    test "${#outputs[@]}" = 2
    test -f output_00002/COMPLETE
    test "$(stat -c %s output_00002/data_00002.h5)" -lt "$budget"
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - "$target" <<'PY'
import json,math,sys
from pathlib import Path
import h5py
snapshot=Path('output_00002/data_00002.h5')
with h5py.File(snapshot,'r') as data:
    attrs=data['header'].attrs
    a=float(attrs['aexp'].item())
    if not math.isclose(a,float(sys.argv[1]),rel_tol=1e-10):
        raise ValueError('LCDM missed the matched QUMOND epoch')
    if int(attrs['levelmin'].item())!=8 or not (float(attrs['omega_m'].item())>float(attrs['omega_b'].item())>0):
        raise ValueError('Unexpected LCDM checkpoint header')
    if 'hydro' not in data or 'particles' not in data:
        raise ValueError('Missing full physics checkpoint fields')
    report=dict(aexp=a,redshift=1/a-1,coarse_step=int(attrs['nstep_coarse'].item()),file_bytes=snapshot.stat().st_size,file_groups=sorted(data.keys()))
Path('verification.json').write_text(json.dumps(report,indent=2)+'\n')
PY
    products+=(verification.json output_00002/{COMPLETE,data_00002.h5,info_00002.txt})
    marker=LCDM_G434_FULLPHYSICS_RESTART_MATCHED_EPOCH_VERIFIED
fi
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log tree_summary.json sink_tree_audit_rank*.txt "${products[@]}" > artifacts.sha256
echo "$marker" > COMPLETE
