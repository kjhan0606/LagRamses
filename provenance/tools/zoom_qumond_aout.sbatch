#!/bin/bash
#SBATCH --job-name=rar-zoom-q-aout
#SBATCH --partition=normal
#SBATCH --ntasks=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_q_aout_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_q_aout_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_qumond_aout.sbatch")
out=$base/runs/zoom_q_aout_${SLURM_JOB_ID:?}
fixture=$base/runs/qumond_mpi_stellar_1763716
smooth=$base/runs/qumond_cosmo_stellar_1751171
solver=$base/runs/g451_first_q_1801737/ramses_final3d
case ${2:-smooth} in
    smooth) gas=$smooth ;;
    dense) gas=$fixture/ranks_1 ;;
    *) exit 2 ;;
esac
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  $solver" | sha256sum --strict -c -
grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED "$fixture/COMPLETE"
test -s "$smooth/COMPLETE"
(cd "$fixture"; grep '  ranks_1/run/effective.nml$' artifacts.sha256 | sha256sum --strict -c -)
ln -s "$fixture/ranks_1/ssp" .
git -C "$repo" show "$rev:provenance/tools/lcdm_g434_metal_layout.py" >lcdm_g434_metal_layout.py
for lev in 3 4 5; do
    mkdir "ic$lev"
    for file in "$gas/ic$lev"/ic_*; do ln -s "$file" "ic$lev/"; done
    ln -s ic_refmap "ic$lev/ic_pvar_00014"
    /usr/bin/python3 -B - "$lev" <<'TRACER'
from pathlib import Path
import sys
from lcdm_g434_metal_layout import uniform_files
level=int(sys.argv[1])
values={13:level/128.}
uniform_files(Path(f"ic{level}"),values)
uniform_files(Path(f"ic{level}"),values,check=True)
TRACER
done
mkdir fresh restart
for mode in fresh restart; do
    if [[ $mode == fresh ]]; then epoch=.020003; else epoch=.020009; fi
    sed -e "s/^ aout=1.1$/ aout=$epoch\n match_aout=.true./" "$fixture/ranks_1/run/effective.nml" >"$mode/effective.nml"
    sed -i -e 's/^ ic_refmap_fixed=.true.$/ ic_refmap_fixed=.false./' -e 's/^ m_refine=.*$/ m_refine=3*64.,7*8./' \
        -e '/^ ivar_refine=/a\ rar_composite_birth=.true.\n rar_birth_level=10\n rar_birth_cut=0.5\n interpol_type=0' \
        -e '/^ ngridtot=/a\ ngridmax_auto=.false.' "$mode/effective.nml"
    grep -Fxq ' interpol_type=0' "$mode/effective.nml"
    if [[ $mode == restart ]]; then
        sed -i -e 's/^ nrestart=0$/ nrestart=1/' -e '/^ outformat=/a\ informat="hdf5"' "$mode/effective.nml"
    fi
    for setting in noutput=1 "aout=$epoch" match_aout=.true. tout=1.0d100 foutput=1000000000 fbackup=1000000000; do
        grep -Fxq " $setting" "$mode/effective.nml"
    done
done
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt 1073741824
echo "Small QUMOND output-clock test using $gas and interpol_type=0. $out/{fresh,restart}/effective.nml. Each noutput=1, aout=.020003 then .020009. Two new HDF5 dumps; 128 MiB budget each. No periodic dumps or backups. Available bytes $free." | tee policy.txt
git -C "$repo" show "$rev:provenance/tools/zoom_hydro_runtime.sh" >runtime.sh
model=q
source runtime.sh
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.001953125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.001953125
export RAR_HDF5_PRESERVE_HILBERT=1
sha256sum "$solver" ic{3,4,5}/* ssp/* fresh/effective.nml restart/effective.nml >inputs.sha256
for mode in fresh restart; do
    cd "$out/$mode"
    if [[ $mode == restart ]]; then ln -s ../fresh/output_00001 .; fi
    srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$solver" effective.nml </dev/null
    grep -q 'Run completed' rank_0.log
    if grep -Eiq 'ERROR:|FATAL:|failed to converge|did not converge|MPI_ABORT|NaN/Inf detected' rank_*.log; then exit 1; fi
    shopt -s nullglob
    dumps=(output_*); backups=(backup_*)
    test "${#backups[@]}" = 0
    if [[ $mode == fresh ]]; then test "${dumps[*]}" = output_00001; else
        test "${dumps[*]}" = 'output_00001 output_00002'
        grep -q RAR_QUMOND_RESTART_CLOCK_V1 rank_0.log
    fi
done
cd "$out"
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB - <<'PY' >result.json
import json
from pathlib import Path
import h5py
import numpy as np
rows=[]
for mode, number, target in [('fresh',1,.020003), ('restart',2,.020009)]:
    d=Path(mode)/f'output_{number:05}'
    assert (d/'COMPLETE').is_file()
    p=d/f'data_{number:05}.h5'
    hinfo=dict(line.split('=',1) for line in (d/f'info_{number:05}.txt').read_text().splitlines() if '=' in line)
    info={k.strip():v.strip() for k,v in hinfo.items()}
    with h5py.File(p) as f:
        h=f['header'].attrs
        a=float(h['aexp'].item())
        step=int(h['nstep_coarse'].item())
        proper=float(h['qumond_proper_time'].item())
        assert np.isfinite(proper)
        assert int(h['qumond_source_generation'].item())==step and step>0
        assert int(info['nstep_coarse'])==step and int(h['qumond_force_enabled'].item())==1
        np.testing.assert_allclose([a,float(info['aexp'])],target,rtol=1e-11,atol=0)
    rows.append(dict(mode=mode,requested=target,aexp=a,step=step,proper_time_code=proper,bytes=p.stat().st_size))
assert rows[0]['step']<rows[1]['step'] and rows[0]['proper_time_code']<rows[1]['proper_time_code']
print(json.dumps(rows,indent=2,allow_nan=False))
PY
sha256sum -c --status inputs.sha256
sha256sum fresh/output_00001/{COMPLETE,data_00001.h5,info_00001.txt} restart/output_00002/{COMPLETE,data_00002.h5,info_00002.txt} >checkpoints.sha256
sha256sum job.sbatch revision.txt inputs.sha256 checkpoints.sha256 policy.txt result.json runtime.sh {fresh,restart}/{effective.nml,rank_*.log} >artifacts.sha256
echo QUMOND_MATCHED_AOUT_RESTART_VERIFIED >COMPLETE
