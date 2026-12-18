#!/bin/bash
#SBATCH --job-name=rar-eint-probe
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_eint_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_eint_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
slope=${2:-1}
[[ "$slope" == 0 || "$slope" == 1 ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_eint_replay.sbatch")
out=$base/runs/peak_eint_replay_$SLURM_JOB_ID
cd "$out";mkdir claimed
mode=${3:-baseline}
case "$mode" in
    limited)
        test "$slope" = 1
        build=$base/builds/peak_limited_1780300; marker=LIMITED_BUILD_VERIFIED
        ;;
    neighbours)
        test "$slope" = 1
        build=$base/builds/peak_neighbours_1780213; marker=NEIGHBOURS_BUILD_VERIFIED
        ;;
    stencil)
        test "$slope" = 1
        build=$base/builds/peak_stencil_1780151; marker=STENCIL_BUILD_VERIFIED
        ;;
    baseline) build=$base/builds/peak_eint_stage_1779808; marker=EINT_STAGE_BUILD_VERIFIED ;;
    no_predictor|work_shadow|coupled)
        test "$slope" = 1
        build=$base/builds/peak_predictor_1779894; marker=PREDICTOR_BUILD_VERIFIED
        if [[ "$mode" == work_shadow ]]; then
            build=$base/builds/peak_eint_stage_1779948; marker=EINT_STAGE_BUILD_VERIFIED
        fi
        if [[ "$mode" == coupled ]]; then
            build=$base/builds/peak_eint_stage_1779989; marker=EINT_WORK_BUILD_VERIFIED
            ln -s "$base/runs/peak_eint_replay_1779954" shadow
            (cd shadow;sha256sum --strict --status -c artifacts.sha256)
        fi
        cmp effective.nml "$base/runs/peak_eint_replay_1779815/effective.nml"
        ln -s "$base/analysis/peak_eint_audit_1779825" control
        (cd control;sha256sum --strict --status -c artifacts.sha256)
        ;;
    *) exit 1 ;;
esac
(cd "$build";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
steps=2
if [[ "$mode" == stencil || "$mode" == neighbours || "$mode" == limited ]];then
    steps=10
    ln -s "$base/runs/peak_parent_lepoch_1780046" ref
    (cd ref;sha256sum --strict --status -c inputs.sha256)
else
ln -s "$base/runs/peak_parent_lepoch_1774585" ref
(cd ref;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
fi
cmp effective.nml <(sed -e "s/^ slope_type=1$/ slope_type=$slope/" -e "s/^ nstepmax=64$/ nstepmax=$steps/;s/^ aout=.*/ aout=1.1/" ref/effective.nml)
ln -s ref/{ic8,ssp} .
cp "$build/ramses_final3d" .
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_eint_replay.py" > probe.py
if [[ "$mode" == stencil || "$mode" == neighbours ]]; then git -C "$repo" show "$rev:provenance/tools/peak_stencil_check.py" > stencil.py; fi
if [[ "$mode" == limited ]]; then git -C "$repo" show "$rev:provenance/tools/peak_limit_check.py" > limit.py; fi
budget=1073741824
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
target=1.1

for field in "slope_type=$slope" cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=8 nparttot=64000000 omega_m=0.315 omega_l=0.685 ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' "nstepmax=$steps" noutput=1 \
    "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    use_mond=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
echo "$steps fixed L8 LCDM steps in 100 Mpc/h. Cooling and stellar channels active, no unresolved AGN, dust or RT. $out/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 no snapshots or backups. Budget=$budget free=$free." | tee output_policy.txt
for name in peak_parent_lstep lcdm_g434_metal_pair; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum job.sbatch revision.txt ramses_final3d effective.nml output_policy.txt *.py ic8/ic_* ssp/* "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if [[ "$mode" == no_predictor ]]; then grep -Fxq PEAK_ZERO_PREDICTOR "$f"; fi
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
if [[ "$mode" == limited ]];then
    /home/kjhan/miniconda3/bin/python -IsB limit.py "$steps" > probe.json
    sha256sum --strict --status -c inputs.sha256
    test "$(du -sb .|cut -f1)" -lt "$budget"
    sha256sum inputs.sha256 effective.nml revision.txt limit.py probe.json timing.txt rank_*.log > artifacts.sha256
    echo LIMITED_REPLAY_VERIFIED > COMPLETE
    exit 0
fi
if [[ "$mode" == stencil || "$mode" == neighbours ]];then
    /home/kjhan/miniconda3/bin/python -IsB stencil.py "$mode" > probe.json
    sha256sum --strict --status -c inputs.sha256
    test "$(du -sb .|cut -f1)" -lt "$budget"
    sha256sum inputs.sha256 effective.nml revision.txt stencil.py probe.json timing.txt rank_*.log > artifacts.sha256
    if [[ "$mode" == neighbours ]];then
        sha256sum faces.txt >> artifacts.sha256
        echo NEIGHBOUR_CAPTURE_VERIFIED > COMPLETE
    else
        echo STENCIL_REPLAY_VERIFIED > COMPLETE
    fi
    exit 0
fi
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB peak_parent_lstep.py > summary.json
/home/kjhan/miniconda3/bin/python -IsB probe.py "$slope" "$mode" > probe.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 effective.nml probe.json summary.json timing.txt rank_*.log > artifacts.sha256
echo EINT_REPLAY_VERIFIED > COMPLETE
