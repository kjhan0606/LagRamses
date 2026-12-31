#!/bin/bash
#SBATCH --job-name=rar-g451-llf32-check
#SBATCH --partition=normal
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=00:18:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_llf32_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_llf32_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
deck_hash=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ && $deck_hash =~ ^[a-f0-9]{64}$ ]]
[[ $SLURM_NTASKS == 32 && $SLURM_MEM_PER_CPU == 8192 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
root=$base/runs/g451_z39_l32_llf_check_$SLURM_JOB_ID
prior=$base/runs/g451_step621_l_1804836
reference=$base/runs/g451_z39_llf_check_l_1910379
build=$base/builds/g451_live_reader_l_1897471
mkdir "$root"
cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
free=$(df -B1 --output=avail "$base" | tail -n 1)
(( free > 2*1024**3 ))
(cd "$prior"
 grep -Fxq 'G451_STEP621_VERIFIED l' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
(cd "$reference"
 grep -Fxq G451_LLF_CONTROL_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$build"
 grep -Fxq G451_LIVE_BUILT_l COMPLETE
 sha256sum --strict --status -c artifacts.sha256 binary.sha256 inputs.sha256 parents.sha256)
sha256sum "$prior"/{artifacts.sha256,checkpoint.sha256} "$reference"/artifacts.sha256 \
    "$build"/{artifacts.sha256,binary.sha256} >parents.sha256
for name in ic{8..12} ssp output_00004; do ln -s "$prior/$name" .; done
cp "$build/source/bin/ramses_final3d" .
echo "96ec3089fe8640418a4833e77914f3137cdb9fa36be64aa2f3d9d6e2260d0892  ramses_final3d" |
    sha256sum --strict --status -c -
sed -e 's/ngridmax=5000000$/ngridmax=0/' -e 's/npartmax=32000000$/npartmax=0/' \
    "$reference/effective.nml" >effective.nml
echo "$deck_hash  effective.nml" | sha256sum --strict --status -c -
for key in nrestart=4 nstepmax=774 noutput=1 aout=1.1 tout=1.0d100 \
    foutput=1000000000 fbackup=1000000000 slope_type=9 "riemann='llf'" ngridmax=0 npartmax=0 \
    ngridtot=40000000 nparttot=256000000 hydro=.true. use_mond=.false. pic=.true. poisson=.true. \
    agn=.true. metal=.true. cooling=.true. rt=.false. dust_mass_enabled=.false. \
    use_fftw=.true. abort_on_mg_nonconvergence=.true.; do
    test "$(sed 's/^[[:space:]]*//' effective.nml | grep -Fxc "$key")" = 1
done
for f in zoom_resume.py zoom_hydro_runtime.sh; do git -C "$repo" show "$rev:provenance/tools/$f" >"$f";done
for f in check_qumond_cosmo_step.py check_grafic_zoom_reader.py; do git -C "$repo" show "$rev:tests/$f" >"$f";done
cmp zoom_hydro_runtime.sh "$reference/zoom_hydro_runtime.sh"
printf '%s\n' "Two G451 LCDM LLF updates at z=48.982 on 32 shared MPI ranks, 8 GiB per rank." \
    "Effective input $root/effective.nml. noutput=1, aout=1.1, tout=1e100, foutput=fbackup=1e9." \
    "Zero planned snapshots or backups. Available bytes $free." >policy.txt
cat policy.txt
sha256sum job.sbatch effective.nml ramses_final3d revision.txt parents.sha256 policy.txt \
    *.py zoom_hydro_runtime.sh >inputs.sha256
model=l
out=$root
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=0
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
outputs=(output_[0-9]* backup_*)
logs=(rank_*.log)
[[ "${outputs[*]}" == output_00004 && ${#logs[@]} == 32 ]]
for marker in 'MUSCL: minmod with sound speed velocity slope limit' \
    'STELLAR_SOURCE_RESTART_IDENTITY_PASS' 'HDF5 particle restore done.' 'FFT direct solve DONE' \
    'Run completed'; do
    grep -Fq "$marker" rank_0.log
done
grep -Eq 'RAR_LCDM_RESTORED_DM_V1 +51043042 *$' rank_0.log
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|nonpositive|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}";then exit 1;fi
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - "$reference/rank_0.log" <<'PY' >comparison.json
import json
from pathlib import Path
import re
import sys

import numpy as np
from check_qumond_cosmo_step import records
from zoom_resume import check_layout

def measured(log, tag):
    log = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log)
    rows = records(log, "RAR_GLOBAL_INVENTORY_V1" + tag, 33)
    rows = rows[np.isin(rows[:, 0], [772, 773])]
    np.testing.assert_array_equal(rows[:, 0], [772, 773])
    assert np.isfinite(rows).all()
    return rows

reference = Path(sys.argv[1]).read_text()
current = Path("rank_0.log").read_text()
count=51_043_042
check_layout("l", reference, 8, 8, count)
check_layout("l", current, 8, 32, count)
history = {}
# Column 29 counts repeated visits of rank-local particle lists.
columns = [i for i in range(33) if i != 29]
for phase in ("before_agn", "after_cooling"):
    a,b = measured(reference, phase), measured(current, phase)
    assert np.all(b[:, 22] == count) and not b[:, 24:29].any() and not b[:, 30:].any()
    np.testing.assert_allclose(b[:, columns], a[:, columns], rtol=1e-7, atol=1e-25)
    history[phase] = dict(reference_revisited_slots=a[:, 29].tolist(),
                          measured_revisited_slots=b[:, 29].tolist(),
                          max_relative_gas_mass_difference=float(np.max(abs(b[:, 3]/a[:, 3]-1))),
                          max_relative_gas_energy_difference=float(np.max(abs(b[:, 7]/a[:, 7]-1))),
                          final_aexp=float(b[-1, 1]))
timings = [list(map(float,re.findall(r"Time elapsed since last coarse step:\s+([\d.]+) s",log)))
           for log in (reference, current)]
assert all(len(x)==2 and min(x)>0 for x in timings)
print(json.dumps(dict(input_step=772, completed_updates=2, hydro_transport="llf_sonic_minmod",
                      saved_writer_ranks=8, reference_ranks=8, tested_ranks=32, new_snapshots=0,
                      seconds_per_update=dict(reference=timings[0],candidate=timings[1]),
                      second_update_speedup=timings[0][1]/timings[1][1], comparisons=history),
                 indent=2, allow_nan=False))
PY
(cd "$prior";sha256sum --strict --status -c checkpoint.sha256)
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum rank_*.log >logs.sha256
sha256sum job.sbatch revision.txt effective.nml policy.txt inputs.sha256 parents.sha256 \
    comparison.json logs.sha256 >artifacts.sha256
echo G451_LLF32_RESTART_VERIFIED >COMPLETE
