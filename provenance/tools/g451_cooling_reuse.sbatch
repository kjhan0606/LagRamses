#!/bin/bash
#SBATCH --job-name=rar-g451-cooling-reuse
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_cooling_reuse_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_cooling_reuse_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
[[ $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_cooling_reuse.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
reference=$base/builds/peak_morton_1793072
native=$base/builds/g451_l13_initial_q_1914857
input=$base/runs/astra_sequential_seed_run_1781748
g451=$base/runs/g451_first_q_1914869
(cd "$reference"; sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
(cd "$native"; grep -Fxq G451_L13_Q_INITIAL_BALANCE_BUILD_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 binary.sha256 unchanged.sha256 parent.sha256)
(cd "$input"; grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256)
cmp "$native/source/bin/ramses_final3d" "$g451/ramses_final3d"

free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 4*1024**3 ))
out=$base/analysis/g451_cooling_reuse_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cat >policy.txt <<EOF
Four ranks. The same eight-step QUMOND seed and cooling input for both arms.
Effective namelists: $out/baseline/effective.nml and $out/reused/effective.nml.
noutput=1 at unreachable aout=1.1, tout=1e100. One verified snapshot per arm at foutput=8 and zero backups.
Estimate 52 MiB each from the earlier seed run. Reserve 4 GiB for snapshots, build and logs. Free bytes $free.
Remove these two test snapshots only after checking both complete inventories and HDF5 states.
EOF
sha256sum "$reference"/{artifacts.sha256,objects.sha256} "$native"/{artifacts.sha256,binary.sha256} \
    "$input"/{inputs.sha256,continuous/effective.nml} "$g451"/{runtime.sh,ramses_final3d} >parents.sha256
mkdir -p source/bin source/patch/{lagRamses,cuRamses} baseline reused
cp "$reference/source/bin/"*.{o,mod} source/bin/
cp "$native/source/bin/init_refine.o" source/bin/
cp "$reference/source/patch/cuRamses/diag_eint.f90" source/patch/cuRamses/
cp "$reference/source/patch/lagRamses/"{qumond_composite_runtime.f90,amr_index.h} source/patch/lagRamses/
show provenance/tools/g451_cooling_reuse_l13.patch >cooling.patch
(cd source; git apply --check ../cooling.patch; git apply ../cooling.patch)
grep -vE '  source/bin/((init_refine|diag_eint|qumond_composite_runtime)\.o|qumond_composite_runtime\.mod)$' \
    "$reference/objects.sha256" >unchanged.sha256
sha256sum --strict --status -c unchanged.sha256 parents.sha256
cmp source/bin/init_refine.o "$native/source/bin/init_refine.o"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$reference/compiler.txt"
for object in diag_eint qumond_composite_runtime; do
    grep -E "^mpiifx .* -c .* -o $object\\.o$" "$reference/make.log" >"$object.compile"
    test "$(wc -l <"$object.compile")" = 1
    read -ra compile <"$object.compile"
    (cd source/bin; "${compile[@]}") >"$object.log" 2>&1 || { cat "$object.log" >&2; exit 1; }
done
grep '^mpiifx .* -o ramses_final3d ' "$reference/make.log" >link.txt
test "$(wc -l <link.txt)" = 1
read -ra link <link.txt
(cd source/bin; "${link[@]}") >link.log 2>&1 || { cat link.log >&2; exit 1; }
sha256sum --strict --status -c unchanged.sha256 parents.sha256
sha256sum source/bin/{diag_eint.o,qumond_composite_runtime.o,qumond_composite_runtime.mod,init_refine.o,ramses_final3d} \
    >candidate.sha256

show tests/check_qumond_cosmo_step.py >check_qumond_cosmo_step.py
cp "$g451/runtime.sh" .
ln -s "$input"/{ic3,ic4,ic5,ssp} .
for arm in baseline reused; do
    ln -s "$input/ssp" "$arm/"
    sed -e 's/^ ngridtot=15000$/ ngridtot=120000/' -e 's/^ foutput=4$/ foutput=8/' \
        "$input/continuous/effective.nml" >"$arm/effective.nml"
    for key in cosmo=.true. hydro=.true. pic=.true. use_mond=.true. poisson=.true. use_fftw=.true. \
        cooling=.true. metal=.true. sink=.true. agn=.true. sink_AGN=.true. smbh=.true. rt=.false. \
        dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true. nrestart=0 nstepmax=8 \
        ngridtot=120000 noutput=1 aout=1.1 tout=1.0d100 foutput=8 fbackup=1000000000; do
        test "$(sed 's/^[[:space:]]*//' "$arm/effective.nml" | grep -Fxc "$key")" = 1
    done
done
cmp baseline/effective.nml reused/effective.nml
for level in 3 4 5; do
    test "baseline/../ic$level" -ef "$input/ic$level"
    grep -Fq "'../ic$level'" baseline/effective.nml
done
sha256sum baseline/effective.nml reused/effective.nml >namelists.sha256
model=q
source runtime.sh
unset RAR_QUMOND_SECANT_GUESS
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
cat policy.txt
for arm in baseline reused; do
    (
        cd "$arm"
        binary=$native/source/bin/ramses_final3d
        if [[ $arm == reused ]]; then binary=$out/source/bin/ramses_final3d; fi
        srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
            --output=rank_%t.log --error=rank_%t.log "$binary" effective.nml </dev/null >launcher.log 2>&1
        shopt -s nullglob
        dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
        [[ ${dumps[*]} == output_00001 && ${#backups[@]} == 0 && ${#logs[@]} == 4 ]]
        test ! -L output_00001 && test -s output_00001/data_00001.h5
        grep -Fxq 00001 output_00001/COMPLETE
        for marker in 'Run completed' RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1 \
            RAR_SEQUENTIAL_SEED_V1; do grep -Fq "$marker" rank_0.log; done
        grep -Fq RAR_STELLAR_BIRTH_V1 rank_*.log
        if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT|neg_cells= *[1-9]|godunov[+]sync lev=' rank_*.log; then exit 1; fi
    )
done
/home/kjhan/miniconda3/bin/python -sB - <<'PY' >result.json
import h5py
import json
import numpy as np
from pathlib import Path
import re
from check_qumond_cosmo_step import records

names = ("baseline", "reused")
logs = {a: (Path(a) / "rank_0.log").read_text() for a in names}
arrays = {}
for label in ("before", "after"):
    marker = "RAR_GLOBAL_INVENTORY_V2" + label + "_cooling"
    a, b = (records(logs[arm], marker, 36) for arm in names)
    if not len(a) or not np.isfinite(a).all() or not np.all(a[:, 4] == 19):
        raise ValueError("Missing cooling inventory")
    np.testing.assert_array_equal(a, b)
    arrays[label] = a

before, after = (arrays[label] for label in ("before", "after"))
np.testing.assert_array_equal(before[:, :5], after[:, :5])
reuse = 0
for i, j in zip(range(len(after) - 1), range(1, len(before)), strict=True):
    if after[i, 0] == before[j, 0]:
        np.testing.assert_equal(after[i, 3], before[j, 3] + 1)
        np.testing.assert_array_equal(np.delete(after[i], 3), np.delete(before[j], 3))
        reuse += 1
if not reuse or not np.any(before[:, 9] != after[:, 9]):
    raise ValueError("Expected repeated inventories and a nonzero cooling/heating update")

files = tuple(Path(arm) / "output_00001/data_00001.h5" for arm in names)
n_data = 0
n_groups = 0
with h5py.File(files[0], "r") as left, h5py.File(files[1], "r") as right:
    all_paths = ([], [])
    for f, keys in zip((left, right), all_paths, strict=True):
        f.visit(keys.append)
    if all_paths[0] != all_paths[1]:
        raise ValueError("HDF5 field paths differ")
    for path in ["", *all_paths[0]]:
        a, b = (f[path] if path else f for f in (left, right))
        if type(a) != type(b) or a.attrs.keys() != b.attrs.keys():
            raise ValueError(f"HDF5 metadata differ at {path}")
        for attr in a.attrs:
            np.testing.assert_array_equal(a.attrs[attr], b.attrs[attr], err_msg=f"{path}/{attr}")
        if isinstance(a, h5py.Dataset):
            if a.dtype != b.dtype or a.shape != b.shape:
                raise ValueError(f"HDF5 dtype or shape differs at {path}")
            np.testing.assert_array_equal(a[()], b[()], err_msg=path)
            n_data += 1
        else:
            n_groups += 1
    header = left["header"].attrs
    stars = int(left["particles"].attrs["nstar_tot"].item())
    sinks = int(left["sinks"].attrs["nsink"].item())
    step = int(header["nstep_coarse"].item())
    aexp = float(header["aexp"].item())
    if step != 8 or stars <= 0 or sinks <= 0:
        raise ValueError("The replay did not reach the tested stellar and sink state")
ticks = {arm: [float(x) for x in re.findall(r"Time elapsed since last coarse step:\s+([0-9.]+)", log)]
         for arm, log in logs.items()}
if any(len(t) != 8 for t in ticks.values()):
    raise ValueError("Incomplete timing record")
print(json.dumps(dict(step=step, aexp=aexp, stars=stars, sinks=sinks, datasets=n_data, groups=n_groups,
                      cooling_records_per_arm=2 * len(before), avoided_whole_box_reductions_per_arm=reuse,
                      coarse_step_seconds=ticks, snapshot_file_bytes=[f.stat().st_size for f in files]),
                 indent=2, allow_nan=False))
PY
sha256sum --strict --status -c namelists.sha256 parents.sha256 candidate.sha256
sha256sum baseline/output_00001/* reused/output_00001/* >snapshots.sha256
du -sb baseline/output_00001 reused/output_00001 >cleanup.txt
rm -r -- "$out/baseline/output_00001" "$out/reused/output_00001"
test ! -e baseline/output_00001 && test ! -e reused/output_00001
sha256sum job.sbatch revision.txt policy.txt parents.sha256 cooling.patch compiler.txt *.compile \
    link.txt runtime.sh runtime.txt candidate.sha256 namelists.sha256 check_qumond_cosmo_step.py \
    {baseline,reused}/{effective.nml,rank_*.log} result.json snapshots.sha256 cleanup.txt >artifacts.sha256
echo G451_COOLING_REUSE_VERIFIED >COMPLETE
