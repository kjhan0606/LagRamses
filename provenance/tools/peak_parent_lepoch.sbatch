#!/bin/bash
#SBATCH --job-name=rar-l100-z49
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_lepoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_lepoch_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_lepoch.sbatch")
mode=${2:-baseline}
limit=0.025
work=0
limited=0
if [[ "$mode" == limited_half ]];then
    limit=0.0125
    mode=limited_epoch
fi
if [[ "$mode" == limited_epoch ]];then
    limited=1
    mode=work_epoch
fi
if [[ "$mode" == work_epoch ]];then
    work=1
    mode=minmod_quarter
fi
if [[ $mode == minmod_sixteenth ]];then
    mode=minmod_quarter
    limit=0.00625
fi
if [[ $mode == quarter || $mode == minmod_quarter ]]; then
    reference=$base/runs/peak_parent_lepoch_1773600
    if [[ $mode == minmod_quarter ]];then reference=$base/runs/peak_parent_lepoch_1774585;fi
    (cd "$reference"; grep -Fxq LCDM100_EPOCH_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
else
    [[ $mode == baseline || $mode == minmod ]]
fi
seed=$base/initial_conditions/peak_parent_music_1772889
prior=$base/runs/peak_parent_lstep_1772907
qrun=$base/runs/peak_parent_qepoch_1773594
limiter=2
if [[ $mode == minmod || $mode == minmod_quarter ]]; then
    qrun=$base/runs/peak_parent_qepoch_minmod_1774530
    limiter=1
    grep -Fxq ' slope_type=1' "$qrun/effective.nml"
    echo "5c54846bdc42a65c3dd63ed9ce0094340adf5a28d860bc41ca76d579d71a60e9  $prior/effective.nml" | sha256sum -c -
fi
(cd "$qrun"; grep -Fxq Q100_EPOCH_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
target=$(/home/kjhan/miniconda3/bin/python3 -B -c 'import json,sys; a=json.load(open(sys.argv[1]))["aexp"]; assert .020<=a<.021; print(a)' "$qrun/summary.json")
selection=$base/analysis/peak_random_parent_1772856
(cd "$prior"; grep -Fxq LCDM100_TWO_STEPS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$selection"; grep -Fxq RANDOM_PARENT_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
budget=10737418240
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt $((2*budget))
out=$base/runs/peak_parent_lepoch_$SLURM_JOB_ID
if [[ $mode == minmod_quarter ]];then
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
ln -s "$prior"/{ic8,ssp} .
cmp selection.json "$qrun/selection.json"
if [[ $mode == quarter || $mode == minmod_quarter ]]; then
    for file in ramses_final3d selection.json ic8/ic_* ssp/*; do cmp "$file" "$reference/$file"; done
    echo "5c54846bdc42a65c3dd63ed9ce0094340adf5a28d860bc41ca76d579d71a60e9  $prior/effective.nml" | sha256sum -c -
fi
steps=64
sed -e "s/^ slope_type=2$/ slope_type=$limiter/" -e "s/^ nstepmax=2$/ nstepmax=$steps/" -e "s/^ aout=1.1$/ aout=$target/" \
    -e '/^ noutput=1$/a\ match_aout=.true.' "$prior/effective.nml" > candidate.nml
if [[ $mode == quarter || $mode == minmod_quarter ]]; then
    cmp candidate.nml "$reference/effective.nml"
    sed -i '/^ nstepmax=64$/a\ aexp_step_limit=0.025' candidate.nml
    grep -Fxq ' aexp_step_limit=0.025' candidate.nml
    cmp <(sed '/^ aexp_step_limit=0.025$/d' candidate.nml) "$reference/effective.nml"
    if [[ $limit == 0.0125 ]];then
        intermediate=$base/runs/peak_parent_lepoch_1780374
        (cd "$intermediate"; grep -Fxq LCDM100_LIMITED_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp candidate.nml "$intermediate/effective.nml"
        sed -i 's/^ aexp_step_limit=0.025$/ aexp_step_limit=0.0125/' candidate.nml
        grep -Fxq " aexp_step_limit=$limit" candidate.nml
    fi
    if [[ $limit == 0.00625 ]];then
        intermediate=$base/runs/peak_parent_lepoch_1775998
        (cd "$intermediate";grep -Fxq LCDM100_EPOCH_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp candidate.nml "$intermediate/effective.nml"
        cmp ramses_final3d "$intermediate/ramses_final3d"
        steps=128
        sed -i 's/^ nstepmax=64$/ nstepmax=128/;s/^ aexp_step_limit=0.025$/ aexp_step_limit=0.00625/' candidate.nml
        grep -Fxq " aexp_step_limit=$limit" candidate.nml
    fi
    echo "LCDM time sensitivity only. Baseline $reference, limit 0.1 to $limit." > variation.txt
fi
if [[ $mode == minmod_quarter ]];then
    cmp candidate.nml effective.nml
else
    mv candidate.nml effective.nml
fi
if ((work));then
    if ((limited));then
        pilot=$base/runs/peak_eint_replay_1780304
        build=$base/builds/peak_limited_1780300
        audit=$base/analysis/peak_limit_budget_1780334
        (cd "$pilot";grep -Fxq LIMITED_REPLAY_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        (cd "$build";grep -Fxq LIMITED_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
        (cd "$audit";grep -Fxq LIMIT_BUDGET_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 sources.sha256)
        git -C "$repo" show "$rev:provenance/tools/peak_limit_check.py" > limit.py
        cmp limit.py "$pilot/limit.py"
        if [[ $limit == 0.0125 ]];then
            cmp "$intermediate/ramses_final3d" "$build/ramses_final3d"
            cmp <(sed 's/^ aexp_step_limit=0.0125$/ aexp_step_limit=0.025/' effective.nml) "$intermediate/effective.nml"
        else
            cmp effective.nml "$base/runs/peak_parent_lepoch_1780046/effective.nml"
        fi
    else
    pilot=$base/runs/peak_eint_replay_1779995
    build=$base/builds/peak_eint_stage_1779989
    (cd "$pilot";grep -Fxq EINT_REPLAY_VERIFIED COMPLETE;grep -Fq '"positive_after_kicks": true' probe.json;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    (cd "$build";grep -Fxq EINT_WORK_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    fi
    cmp "$pilot/ramses_final3d" "$build/ramses_final3d"
    if [[ $limit != 0.0125 ]];then cmp effective.nml "$base/runs/peak_parent_lepoch_1775998/effective.nml";fi
    cp "$build/ramses_final3d" .
    cat "$build/revision.txt" >> executable_revisions.txt
    ln -s "$base/runs/peak_eint_replay_1779954" shadow
    (cd shadow;sha256sum --strict --status -c artifacts.sha256)
    git -C "$repo" show "$rev:provenance/tools/peak_eint_replay.py" > probe.py
    if ((limited));then
        if [[ $limit == 0.0125 ]];then
            echo "Only the expansion step cap changes from 0.025 to 0.0125 versus 1780374." > variation.txt
        else
        echo "Fixed-grid limited flux versus 1780046 with the same old-state work. Build 1780300." > variation.txt
        fi
    else
    echo "Old-state work at fixed limit 0.025 vs 1775998. Diagnostic binary 1779989." > variation.txt
    fi
fi
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=8 nparttot=64000000 omega_m=0.315 omega_l=0.685 match_aout=.true. ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' "nstepmax=$steps" noutput=1 \
    "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    use_mond=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "slope_type=$limiter" "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
echo "Fixed 100 Mpc/h gas parent, L8 LCDM slope_type=$limiter, cooling and stellar channels on, unresolved AGN, RT and dust off. $out/effective.nml nstepmax=$steps noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One z~49 HDF5 dump estimated 5-7 GB, no backups, budget $budget free $free." | tee output_policy.txt
git -C "$repo" show "$rev:provenance/tools/peak_parent_epoch.py" > peak_parent_epoch.py
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
for name in peak_parent_lstep lcdm_g434_metal_pair; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum "$qrun/summary.json" selection.json job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$seed/artifacts.sha256" > inputs.sha256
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
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
test -f output_00001/COMPLETE
test -s output_00001/data_00001.h5
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
if ((work));then
    count=28
    if [[ $limit == 0.0125 ]];then
        count=$(grep -c '^PEAK_WORK ' rank_0.log)
        ((count>=54 && count<=58))
    fi
    /home/kjhan/miniconda3/bin/python -IsB probe.py 1 work_epoch "$count" > probe.json
    if ((limited));then
        /home/kjhan/miniconda3/bin/python -IsB limit.py "$count" > limit.json
    fi
    grep -Fq '"positive_after_kicks": true' probe.json
fi
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -sB peak_parent_lstep.py "$target" > lcdm_summary.json
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB peak_parent_epoch.py l > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 effective.nml executable_revisions.txt summary.json lcdm_summary.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
if ((work));then
    sha256sum probe.json variation.txt >> artifacts.sha256
    if ((limited));then
        sha256sum limit.json >> artifacts.sha256
        if [[ $limit == 0.0125 ]];then
            echo LCDM100_LIMITED_HALF_VERIFIED > COMPLETE
        else
            echo LCDM100_LIMITED_VERIFIED > COMPLETE
        fi
    else
        echo LCDM100_WORK_VERIFIED > COMPLETE
    fi
elif [[ $mode == quarter || $mode == minmod_quarter ]];then
    if [[ $limit == 0.00625 ]];then
        echo LCDM100_SIXTEENTH_VERIFIED > COMPLETE
    else
        echo LCDM100_QUARTER_VERIFIED > COMPLETE
    fi
else
    echo LCDM100_EPOCH_VERIFIED > COMPLETE
fi
