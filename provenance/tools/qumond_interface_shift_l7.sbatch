#!/bin/bash
#SBATCH --job-name=rar-amr-shift-l7
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_interface_shift_l7_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_interface_shift_l7_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=$1
parent=$base/runs/qumond_parent_interface_1766497
middle=$base/runs/qumond_interface_resolution_1766578
reference=$base/runs/qumond_interface_l7_1766584
archive=$base/initial_conditions/qumond_lcdm_grafic_z49_n256_1260246/ics_qumond/level_008
root=$base/runs/qumond_interface_shift_l7_$SLURM_JOB_ID
[[ $# == 1 ]]
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_interface_shift_l7.sbatch")
(cd "$parent" && grep -Fxq PARENT_STEP_VERIFIED COMPLETE && sha256sum --strict --status -c inputs.sha256 results.sha256)
(cd "$middle" && grep -Fxq QUMOND_INTERFACE_RESOLUTION_VERIFIED COMPLETE && sha256sum --strict --status -c inputs.sha256 results.sha256)
(cd "$reference" && grep -Fxq QUMOND_INTERFACE_L7_VERIFIED COMPLETE && sha256sum --strict --status -c inputs.sha256 results.sha256 prior.sha256)
available=$(df -B1 --output=avail "$base" | tail -1)
test "$available" -gt 5368709120
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" archive "$revision" provenance/tools/qumond_interface_resolution.py provenance/tools/test_qumond_interface_resolution.py \
    tests/check_grafic_zoom_reader.py tests/check_qumond_cosmo_step.py tests/check_qumond_parent_step.py \
    tests/qumond_parent_force.py tests/qumond_cosmo_step.nml.in \
    provenance/results/qumond_parent_spectra_1749701/normalization.json | tar -xf -
cp provenance/results/qumond_parent_spectra_1749701/normalization.json .
cp "$parent/ramses_final3d" .
cmp ramses_final3d "$parent/ramses_final3d"
printf '%s\n' "Fixed two-level gas gravity, base 64, fine 128, at z49. One step per gravity law." \
    "Refinement mask shifted by one quarter of the periodic box in x; gas fields remain fixed." \
    "noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. Full snapshots and backups=0." \
    "Reserve 5 GiB for restricted initial fields, leaf tables and logs. Available bytes $available." \
    "Binary is copied from verified Group 434 parent interface job 1766497." > output_policy.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$root/tests"
python=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$python" -sB provenance/tools/test_qumond_interface_resolution.py > regression.log 2>&1
env -u LD_LIBRARY_PATH "$python" -sB provenance/tools/qumond_interface_resolution.py prepare "$archive" --coarse 6 --shift-x-quarter > effective_namelist_paths.txt
for case in newtonian qumond; do
    for setting in cosmo=.true. hydro=.true. poisson=.true. pic=.false. use_fftw=.true. \
        abort_on_mg_nonconvergence=.true. nstepmax=1 noutput=1 aout=1.1 tout=1.0d100 \
        foutput=1000000000 fbackup=1000000000 levelmin=6 levelmax=7 ngridtot=100000 cooling=.false. \
        metal=.false. rt=.false. sink=.false. eps_star=0. t_star=0. dust_mass_enabled=.false.; do
        grep -Fxq " $setting" "$case/effective.nml"
    done
done
for field in ic_deltab ic_velbx ic_velby ic_velbz; do
    cmp "$parent/ic5/$field" "$middle/ic5/$field"
    cmp "$middle/ic6/$field" "$reference/ic6/$field"
    cmp "$reference/ic6/$field" "ic6/$field"
    cmp "$reference/ic7/$field" "ic7/$field"
done
env -u LD_LIBRARY_PATH "$python" -sB -c 'from pathlib import Path; import numpy as np; from check_qumond_parent_step import read; import sys; a=read(Path(sys.argv[1]),64); b=read(Path(sys.argv[2]),64); np.testing.assert_array_equal(b,np.roll(a,16,axis=2))' "$reference/ic6/ic_refmap" ic6/ic_refmap
sha256sum "$parent/inputs.sha256" "$parent/results.sha256" "$middle/inputs.sha256" "$middle/results.sha256" "$reference/results.sha256" "$reference/high.json" > prior.sha256
cp "$reference/high.json" centered.json
sha256sum job.sbatch revision.txt output_policy.txt prior.sha256 normalization.json ramses_final3d \
    tests/*.py tests/*.in provenance/tools/*.py ic6/* ic7/* */effective.nml \
    "$archive"/ic_deltab "$archive"/ic_velbx "$archive"/ic_velby "$archive"/ic_velbz > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1 RAR_QUMOND_EVOLVE_DT=0.02
unset RAR_QUMOND_EMPTY_PIC RAR_QUMOND_STELLAR_PIC RAR_NATIVE_PARTICLE_ROLE RAR_NATIVE_PARTICLE_CLOUD_WIDTH
unset RAR_GLOBAL_INVENTORY RAR_COOLING_COMMIT_LEDGER
unset RAR_QUMOND_STELLAR_SOURCES RAR_QUMOND_SINK_SOURCES RAR_QUMOND_COMPOSITE_CONTINUUM RAR_QUMOND_COMPOSITE_REGRID
for case in newtonian qumond; do
    (cd "$case" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$root/ramses_final3d" effective.nml > run.log 2>&1)
    grep -Fq 'Run completed' "$case/run.log"
    if grep -Eiq 'failed to converge|NaN/Inf detected|QUMOND composite publication failed|FATAL:|ERROR:' "$case/run.log" ||
       compgen -G "$case/output_*" >/dev/null || compgen -G "$case/backup_*" >/dev/null; then
        exit 1
    fi
done
env -u LD_LIBRARY_PATH "$python" -sB - "$reference/qumond/composite_epoch_00000_leaf.tsv" \
    qumond/composite_epoch_00000_leaf.tsv > geometry.json <<'PYTHON'
import json
from pathlib import Path
import sys
import numpy as np
from check_qumond_cosmo_step import read_epoch

left = read_epoch(Path(sys.argv[1]))[3]
right = read_epoch(Path(sys.argv[2]))[3]
def keys(leaves, shift):
    positions = np.rint(leaves[:, 2:5]*256).astype(int)
    np.testing.assert_array_equal(positions, leaves[:, 2:5]*256)
    positions[:, 0] = (positions[:, 0]+shift) % 256
    rows = np.column_stack((leaves[:, 1].astype(int), positions))
    return rows[np.lexsort((rows[:, 3], rows[:, 2], rows[:, 1], rows[:, 0]))]
np.testing.assert_array_equal(keys(left, 64), keys(right, 0))
print(json.dumps({"leaf_count":len(left), "x_shift_box_fraction":0.25,
                  "matching_shifted_geometry":True}, indent=2))
PYTHON
env -u LD_LIBRARY_PATH "$python" -sB provenance/tools/qumond_interface_resolution.py measure "$archive" \
    --max-reference 256 --newton newtonian/composite_epoch_00000_leaf.tsv \
    --qumond qumond/composite_epoch_00000_leaf.tsv > shifted.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 regression.log geometry.json centered.json shifted.json newtonian/run.log qumond/run.log \
    newtonian/composite_epoch_00000_leaf.tsv qumond/composite_epoch_00000_leaf.tsv > results.sha256
sha256sum --strict --status -c results.sha256
echo QUMOND_INTERFACE_SHIFT_L7_VERIFIED > COMPLETE
