#!/bin/bash
#SBATCH --job-name=rar-sonic-rad
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_sonic_radial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_sonic_radial_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_sonic_radial.sbatch")
case "$mode" in
    q) run=$base/runs/peak_parent_qepoch_minmod_1774530; flag=Q100_EPOCH_VERIFIED ;;
    n) run=$base/runs/peak_parent_nepoch_minmod_1774584; flag=N100_EPOCH_VERIFIED ;;
    l) run=$base/runs/peak_parent_lepoch_1775998; flag=LCDM100_EPOCH_VERIFIED ;;
    early) run=$base/runs/peak_zoom_lepoch_1776871; flag=LCDM_ZOOM_EARLY_VERIFIED ;;
    qzoom) run=$base/runs/peak_dual_series_1776625; flag=DUAL_SERIES_VERIFIED ;;
    zoom) run=$base/runs/peak_zoom_lepoch_1776336; flag=LCDM_ZOOM_EPOCH_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_sonic_radial_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
echo "$run" > source.txt
echo "Read one snapshot on native leaves. Tables only, no snapshots or backups." > output_policy.txt
(cd "$run";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
if [[ $mode == qzoom ]];then
    (cd "$run";sha256sum --strict --status -c full.sha256)
fi
ln -s "$run" run
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" archive "$rev" provenance/tools/{peak_sonic_radial,peak_sonic_flux,peak_sonic_exposure,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
build=$base/builds/peak_cloud_build_1777028
(cd "$build";grep -Fxq CLOUD_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256)
git -C "$repo" show "$rev:provenance/tools/peak_sonic_flux.f90" > probe.f90
sha256sum provenance/tools/*.py target.json probe.f90 "$run/artifacts.sha256" "$build"/{revision.txt,objects.sha256,epoch0.log} run/output_00001/{data_00001.h5,info_00001.txt} > inputs.sha256
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_STACKSIZE=128M MKL_NUM_THREADS=1
ulimit -s unlimited
ulimit -c 0
py=/home/kjhan/miniconda3/bin/python
mpiifx --version > compiler.txt
cmp compiler.txt "$build/compiler.txt"
"$py" -IsB - "$build" <<'PY' > compile.log 2>&1
from pathlib import Path
import shlex,sys,subprocess
b=Path(sys.argv[1])
cc,link=[shlex.split(l) for l in (b/"epoch0.log").read_text().splitlines() if l.startswith("mpiifx ") and "test_qumond_fixed_epoch.o" in l]
cmd=[cc[0],"-qopenmp","-check","bounds","-I"+str(b/"source/bin"),"-c","probe.f90","-o","probe.o"]
print(shlex.join(cmd),flush=True)
subprocess.run(cmd,check=True)
cmd=["probe.o" if x=="test_qumond_fixed_epoch.o" else "probe" if x=="test_qumond_fixed_epoch" else
     str(b/"source/bin"/x) if x.endswith(".o") else x for x in link]
print(shlex.join(cmd),flush=True)
subprocess.run(cmd,check=True)
PY
unset PYTHONOPTIMIZE PYTHONPATH
"$py" -sB provenance/tools/peak_sonic_radial.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 probe.f90 compile.log summary.json flux_summary.json > artifacts.sha256
echo SONIC_RADIAL_VERIFIED > COMPLETE
