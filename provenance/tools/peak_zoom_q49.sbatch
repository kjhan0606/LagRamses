#!/bin/bash
#SBATCH --job-name=rar-zoom-q49
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=40:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_q49_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_q49_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/runs
rev=$1
site=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_q49.sbatch")
root=$base/peak_zoom_q49_$SLURM_JOB_ID
cd "$root"
test "$SLURM_NTASKS" = 16
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$site" site.txt
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
case $site in
    l_PP)
        prior=$base/peak_q320_1789313
        prior_rev=91845fdcd8972e10a80d76be1a19c969cf8f7b46
        prior_script=peak_q320.sbatch
        flag=Q320_VERIFIED
        mode=63
        initial=$base/peak_dual_series_1782177
        meta=peak_reference_zoom_1781057
        exe=587739a928dfcadb3cb3a1a77084962770e6c91ac08b66bfa7c9b662d962d74d
        audit=(z49) ;;
    q_PP)
        prior=$base/peak_qpp_segment_1790730
        prior_rev=bef4d6ce61f190be113a4f08f130d8b6c11ff272
        prior_script=peak_qpp_segment.sbatch
        flag=QPP_320_VERIFIED
        mode=127
        initial=$base/peak_qpp_early_q_1790529
        meta=peak_qpp_zoom_1790373
        exe=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f
        audit=(z49 --native-cloud) ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail .|tail -1)
((free>2**35))
(cd "$prior";grep -Fxq "$flag" COMPLETE
 grep -Fxq "$prior_rev" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$prior_rev:provenance/tools/$prior_script")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
git -C "$repo" show "$rev:provenance/results/$meta/summary.json" >site.json
git -C "$repo" show "$rev:provenance/results/peak_clock_replay_1790754/summary.json" >clock.json
if [[ $mode == 127 ]];then cmp "$prior/site.json" site.json;fi
cmp "$initial/ramses_final3d" "$prior/ramses_final3d"
cmp "$initial/summary.json" "$prior/series.json"
sed 's/^ nrestart=2$/ nrestart=3/;s/^ nstepmax=321$/ nstepmax=622/;s/^ foutput=320$/ foutput=621/' "$prior/effective.nml" | cmp - effective.nml
echo '0327e239ae0fbb58e089eb14046ea355104ee10748afb08288f356f6c5449a04  effective.nml' | sha256sum --strict --status -c -
for setting in nrestart=3 nstepmax=622 noutput=1 aout=1.1 tout=1.0d100 foutput=621 fbackup=1000000000 \
    cosmo=.true. hydro=.true. use_mond=.true. use_fftw=.true. pic=.true. poisson=.true. \
    levelmin=8 levelmax=14 rar_birth_level=14 abort_on_mg_nonconvergence=.true. \
    cooling=.true. haardt_madau=.true. metal=.true. eps_star=0.01 agn=.true. sink_AGN=.true. smbh=.true. \
    rt=.false. radiation_transport=\'none\' dust_mass_enabled=.false.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
grep -Fq "feedback_mode='channel_resolved'" effective.nml
cp "$prior"/{ramses_final3d,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,series.json} .
echo "$exe  ramses_final3d" |sha256sum --strict --status -c -
cp "$prior/rank_0.log" parent.log
cp "$prior/summary.json" parent.json
for name in ic{8..14} ssp;do
    test "$prior/$name" -ef "$initial/$name"
    ln -s "$prior/$name" .
done
ln -s "$prior/output_00003" .
test -f output_00003/COMPLETE
test ! -e output_00004
git -C "$repo" show "$rev:provenance/tools/peak_dual_segment.py" >audit.py
git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" >peak_dual_series.py
/home/kjhan/miniconda3/bin/python -IsB - "$site" "$mode" <<'PY'
import json, math, h5py, sys
from pathlib import Path
def read(name):
    return json.loads(Path(name+'.json').read_text())
assert read("site")["site"]==sys.argv[1]
parent=read("parent")
with h5py.File("output_00003/data_00003.h5") as f:
    h=f["header"].attrs
    assert h["qumond_source_mode"].item()==int(sys.argv[2])
    assert h["nstep_coarse"].item()==h["qumond_source_generation"].item()==parent["checkpoint_step"]==320
    assert h["qumond_birth_level"].item()==14
    for a in (parent["aexp"],h["aexp"].item()):
        assert math.isclose(a,read("clock")["scale_factors"]["320"],rel_tol=1.e-11)
    if int(sys.argv[2])==127:
        for field in ("sink","particle"):
            assert h[f"qumond_{field}_cloud_width"].item()==2**-13
PY
echo "$site mode=$mode $root/effective.nml nrestart=3 nstepmax=622 noutput=1 aout=1.1 tout=1e100 foutput=621 fbackup=1e9. One 12-16 GiB checkpoint, no backups, budget 32 GiB free=$free" >output_policy.txt
sha256sum job.sbatch revision.txt site.txt effective.nml output_policy.txt ramses_final3d *.py *.json parent.log ssp/* "$prior"/{full,artifacts}.sha256 >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE PYTHONPATH
py=/home/kjhan/miniconda3/bin/python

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
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_SECANT_GUESS=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
if [[ $mode == 127 ]];then export RAR_QUMOND_SEQUENTIAL_SEED=1;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
export RAR_HDF5_PRESERVE_HILBERT=1
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*) backups=(backup_*) logs=(rank_*.log)
test "${#outputs[@]}" = 2
test "${#backups[@]}" = 0
test "${#logs[@]}" = 16
test -L output_00003
test -f output_00004/COMPLETE
test ! -L output_00004
env -u LD_LIBRARY_PATH "$py" -sB audit.py "${audit[@]}" >summary.json
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
"$py" -IsB -c 'from pathlib import Path; assert sum(f.stat().st_size for d in (".","output_00004") for f in Path(d).iterdir() if f.is_file() and not f.is_symlink()) < 2**35'
sha256sum rank_*.log output_00004/{COMPLETE,info_00004.txt,data_00004.h5} >full.sha256
sha256sum job.sbatch revision.txt site.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 *.json >artifacts.sha256
echo "ZOOM_Q49_VERIFIED $site" >COMPLETE
