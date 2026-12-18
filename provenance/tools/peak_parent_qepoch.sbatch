#!/bin/bash
#SBATCH --job-name=rar-q100-z49
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_qepoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_qepoch_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_qepoch.sbatch")
seed=$base/initial_conditions/peak_parent_music_1772889
model=${2:-Q}
case "$model" in
    Q) prior=$base/runs/peak_parent_qstep_1772901; tag=qepoch; mond=.true.; flag=T ;;
    N) prior=$base/runs/peak_parent_nstep_1773030; tag=nepoch; mond=.false.; flag=F ;;
    *) exit 2 ;;
esac
limiter=${3:-2}
case "$limiter" in
    2) ;;
    1) tag=${tag}_minmod ;;
    *) exit 2 ;;
esac
cadence=${4:-normal}
dt=0.0425
steps=800
if [[ $cadence == fine ]];then
    [[ $model == Q && $limiter == 1 ]]
    tag=qepoch_minmod_fine
    dt=0.02125
    steps=1600
    coarse=$base/runs/peak_parent_qepoch_minmod_1774530
    (cd "$coarse";grep -Fxq Q100_EPOCH_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
elif [[ $cadence =~ ^(flip|long|minuslong)$ ]]; then
    [[ $limiter == 1 && $5 =~ ^[0-9]+$ ]]
    tag=${tag}_${cadence}
    marker=${cadence^^}_ONLY
    if [[ $cadence == flip ]]; then marker=LONG_PHASE_REVERSED;fi
    seed=$base/initial_conditions/peak_${cadence}_ic_$5
    (cd "$seed"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 products.sha256)
    cmp "$seed/products.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_${cadence}_ic_$5/products.sha256")
else
    [[ $cadence == normal ]]
fi
selection=$base/analysis/peak_random_parent_1772856
(cd "$prior"; grep -Fxq "${model}100_TWO_STEPS_VERIFIED" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$selection"; grep -Fxq RANDOM_PARENT_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
budget=8589934592
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt $((2*budget))
out=$base/runs/peak_parent_${tag}_$SLURM_JOB_ID
if [[ $cadence != normal ]];then
    test -f "$out/effective.nml"
    mkdir "$out/claimed"
else
    mkdir "$out"
fi
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$prior"/{ramses_final3d,executable_revisions.txt} .
cp "$selection/summary.json" selection.json
ln -s "$prior/ssp" ssp
if [[ $cadence =~ ^(flip|long|minuslong)$ ]]; then
    ln -s "$seed/ic8" ic8
    for f in ic8/ic_pvar_*; do cmp "$f" "$prior/$f"; done
else
    ln -s "$prior/ic8" ic8
fi
sed 's/^ nstepmax=2$/ nstepmax=800/;s/^ aout=1.1$/ aout=0.020/' "$prior/effective.nml" > candidate.nml
if [[ $model == N || $model == Q ]]; then
    ref=$base/runs/peak_parent_qepoch_1772914
    (cd "$ref"; sha256sum --strict --status -c inputs.sha256)
    cmp <(sed -e "s/^ use_mond=.false.$/ use_mond=.true./" -e "s/^ nstepmax=800$/ nstepmax=600/" candidate.nml) "$ref/effective.nml"
    for file in ramses_final3d selection.json ssp/*; do cmp "$file" "$ref/$file"; done
    for file in ic8/ic_*;do cmp "$prior/$file" "$ref/$file";done
fi
if [[ $limiter == 1 ]]; then
    ref=$base/runs/peak_parent_qepoch_1773594
    (cd "$ref"; sha256sum --strict --status -c inputs.sha256)
    cmp <(sed "s/^ use_mond=.false.$/ use_mond=.true./" candidate.nml) "$ref/effective.nml"
    sed -i 's/^ slope_type=2$/ slope_type=1/' candidate.nml
    cmp <(sed -e 's/^ use_mond=.false.$/ use_mond=.true./' -e 's/^ slope_type=1$/ slope_type=2/' candidate.nml) "$ref/effective.nml"
fi
if [[ $cadence == fine ]];then
    cmp candidate.nml "$coarse/effective.nml"
    cmp effective.nml <(sed 's/^ nstepmax=800$/ nstepmax=1600/' candidate.nml)
    for f in ramses_final3d selection.json ic8/ic_* ssp/*;do cmp "$f" "$coarse/$f";done
elif [[ $cadence =~ ^(flip|long|minuslong)$ ]];then
    cmp candidate.nml effective.nml
    cmp <(sed 's/^ use_mond=.false.$/ use_mond=.true./' effective.nml) "$base/runs/peak_parent_qepoch_minmod_1774530/effective.nml"
else
    mv candidate.nml effective.nml
fi
target=0.020
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=9 ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' "nstepmax=$steps" noutput=1 \
    "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    "use_mond=$mond" use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "slope_type=$limiter" "gamma=1.6666666666666667" "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
echo "Fixed 100 Mpc/h gas parent, L8 use_mond=$mond slope_type=$limiter, cooling and stellar channels on, unresolved AGN, RT and dust off. $out/effective.nml nstepmax=$steps noutput=1 aout=0.020 tout=1e100 foutput=fbackup=1e9. Fixed dt cap $dt. One z~49 HDF5 dump estimated 3.63 GB, no backups, budget $budget free $free." | tee output_policy.txt
git -C "$repo" show "$rev:provenance/tools/peak_parent_epoch.py" > peak_parent_epoch.py
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum selection.json job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$seed/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=$dt RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
test -f output_00001/COMPLETE
test -s output_00001/data_00001.h5
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk -v flag="$flag" '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!=flag || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB peak_parent_epoch.py q > summary.json
if [[ $cadence == fine ]];then
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$coarse/summary.json" <<'PYTHON'
import json,math,sys
old,new=[json.load(open(f)) for f in [sys.argv[1],"summary.json"]]
assert new["steps"]==2*old["steps"]==1242 and new["initial"]==old["initial"]
assert math.isclose(new["aexp"],old["aexp"],rel_tol=1e-10)
assert math.isclose(new["min_dt"],.02125,rel_tol=1e-12)
assert new["stars"]==new["sinks"]==0
PYTHON
fi
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 effective.nml executable_revisions.txt summary.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
echo "${model}100_EPOCH_VERIFIED" > COMPLETE
