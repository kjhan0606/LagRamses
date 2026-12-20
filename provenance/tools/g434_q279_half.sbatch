#!/bin/bash
#SBATCH --job-name=rar-g434-q279-half
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=08:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_q279_half_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_q279_half_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?commit}
ref=$base/runs/qumond_g434_sources_1765640
build=$base/builds/qumond_g434_fft_1764118
stage=$base/runs/qumond_g434_sources_1763309
receipt=$base/analysis/g434_q279_audit_1794323
py=/home/kjhan/miniconda3/bin/python
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_q279_half.sbatch")
root=${2:?preaudited directory}
mode=${3:-half}
variant=${4:-original}
[[ $variant == original || ( ( $variant == guess || $variant == save280 ) && $mode == expansion ) ]]
case "$mode" in
  half)
    steps=8 cap=0.0425 slope=2
    digest=57b76746356f94055a3f9b9bf0ba6f35698dae32bab60e162a5631f5cbae02d3 ;;
  expansion)
    steps=8 cap=0.085 slope=1
    digest=fe8362c7d625d92e6b3ae43cd22b7ede3abc1e98f2781889cba1ba28032d52d2 ;;
  patchmc)
    steps=4 cap=0.085 slope=2
    digest=6ec50f76390b62db81666777779f7fe68ee378fd40174b0f221504bf490ed1b2 ;;
  minmod|patch)
    steps=4 cap=0.085 slope=1
    digest=69573b8398808eafb2ff0189cbc0d987934b553a51a8f05844210b19215397a4 ;;
  follow)
    steps=12 cap=0.085 slope=1
    digest=a4c7f30dce2e3503e1c47952278d7fab845c1007bc51857e9470f7baec66669c ;;
  sonic)
    steps=4 cap=0.085 slope=9
    digest=656661a17ecaa1623b33988aeb8df51c7ada2cb59af7316c7761aefe4928891a ;;
  *) exit 2 ;;
esac
frequency=1000000000
if [[ $variant == save280 ]];then
    frequency=280
    digest=845486845983fef34c9f8323b4944107727b5d06f1acfe3a4e76b82a5744c98e
fi
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_${mode}_[A-Za-z0-9]{8}$ ]]
test "$(realpath "$root")" = "$root"
cd "$root"
mkdir .claimed
trap 'touch FAILED' ERR
echo "$digest  effective.nml" | sha256sum --strict --status -c -
echo "$SLURM_JOB_ID" >job_id
cp "$0" job.sbatch
echo "$rev" > revision.txt
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
test "$SLURM_NTASKS" -eq 16
test ! -e "$ref/COMPLETE"
grep -Fxq G434_Q276_DIAGNOSTIC_INPUT_ONLY "$receipt/COMPLETE"
grep -Fxq d8b4b8befc858919ea8b1b60179a519eee40c008 "$receipt/revision.txt"
(cd "$receipt"; sha256sum --strict --status -c artifacts.sha256 sources.sha256 checkpoint.sha256)
cmp "$receipt/checkpoint.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_q276_1793793/checkpoint.sha256")
cmp "$receipt/audit.py" <(git -C "$repo" show "$rev:provenance/tools/g434_q279_audit.py")
cp "$receipt"/{failure.json,reference.json,check.py} .
git -C "$repo" show "$rev:provenance/tools/g434_q279_half.py" >verify.py
budget=4294967296
if [[ $variant == save280 ]];then
    budget=$((budget+24*1024**3))
    /usr/lpp/mmfs/bin/mmlsquota -u kjhan --block-size G scratch >quota.txt
    awk '$1=="scratch" && $3=="USR"{found=1;if($6>0 && $6-$4<56)exit 1}END{if(!found)exit 1}' quota.txt
fi
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt $((2*budget))
(cd "$ref"
    echo '63da3b16a47557c278256839b125a93bd47d5a7509255597cc73f4e447f67cb5  inputs.sha256' | sha256sum --strict --status -c -
    sha256sum --strict --status -c inputs.sha256 parents.sha256)
(cd "$build"; sha256sum --strict --status -c artifacts.sha256)
(cd "$stage";grep -Fxq G434_QUMOND_COUPLED_INPUTS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 parents.sha256)
cmp "$ref/ramses_final3d" "$build/ramses_final3d"
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py provenance/tools/qumond_g434_sources.py | tar xf -
index=00006
prior=output_$index
mkdir "$prior"
ln -s "$ref/$prior"/{COMPLETE,data_00006.h5} "$prior/"
ln -s "$ref"/{ic8,ic9,ic10,ic11,ic12,ssp} .
test "$(realpath ssp)" = "$(realpath "$stage/ssp")"
for lvl in 8 9 10 11 12; do
    for field in ic_deltab ic_velb{x,y,z} ic_pvar_0000{1,2,3} ic_refmap; do
        test "$(realpath "ic$lvl/$field")" = "$(realpath "$stage/ic$lvl/$field")"
    done
done
executable=$ref/ramses_final3d
extras=()
if [[ $mode == patch || $mode == patchmc || $mode == expansion ]];then
    fixture=g434_patch_1795463
    marker=G434_PATCH_FIXTURE_VERIFIED
    if [[ $mode == expansion ]];then
        fixture=g434_expansion_1796094
        marker=G434_EXPANSION_FIXTURE_VERIFIED
    fi
    probe=$base/builds/$fixture
    cmp "$probe/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/$fixture/artifacts.sha256")
    (cd "$probe";grep -Fxq "$marker" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$ref";sha256sum --strict --status -c "$probe/original.sha256")
    executable=$probe/ramses_final3d
    git -C "$repo" show "$rev:provenance/tools/g434_qwork.py" >g434_qwork.py
    git -C "$repo" show "$rev:provenance/tools/g434_patch.py" >patch.py
    git -C "$repo" show "$rev:provenance/results/g434_cold_1794939/response.csv" >response.csv
    git -C "$repo" show "$rev:provenance/results/g434_q279_minmod_1794932/summary.json" >minmod.json
    extras=(g434_qwork.py patch.py response.csv minmod.json "$probe/artifacts.sha256")
    if [[ $mode == patchmc ]];then
        cmp effective.nml <(sed -e 's/^ nrestart=5$/ nrestart=6/' -e 's/^ nstepmax=355$/ nstepmax=280/' -e 's/^ aout=0.020$/ aout=1.1/' "$ref/effective.nml")
        git -C "$repo" show "$rev:provenance/results/g434_qepochs_1794365/epochs.json" >epochs.json
        extras+=(epochs.json)
    elif [[ $mode == expansion ]];then
        cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/g434_q279_minmod_1794932/effective.nml" | sed -e 's/^ nstepmax=280$/ nstepmax=284/' -e "s/^ foutput=1000000000$/ foutput=$frequency/")
        census=$base/analysis/g434_exp_read_1796111
        (cd "$census";grep -Fxq EXPANSION_READER_CONTROL_VERIFIED COMPLETE
         sha256sum --strict --status -c artifacts.sha256)
        cmp "$census/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_exp_read_1796111/artifacts.sha256")
        # The census predates the independent check of every AMR level.
        audited=$base/analysis/g434_patch_audit_1797421
        cmp "$audited/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_patch_audit_1797421/artifacts.sha256")
        (cd "$audited";grep -Fxq 'G434_POST_REGRID_AUDIT_VERIFIED expansion 1796115' COMPLETE
         sha256sum --strict --status -c artifacts.sha256 sources.sha256 inputs.sha256)
        cmp "$audited/audit.py" patch.py
        cmp "$audited/centers_276.csv" "$census/centers_276.csv"
        extras+=("$audited/artifacts.sha256")
        if [[ $variant == guess ]];then
            candidate=$base/builds/g434_guess_1797569
            (cd "$candidate"
             grep -Fxq G434_GUESS_LINK_FIXTURE_VERIFIED COMPLETE
             echo 'f0c9f76eda385f3e63113e643d714a843f0914fccbb79ec5a179cb943faf3cbe  artifacts.sha256'|sha256sum --strict --status -c -
             sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
            cmp "$candidate/reference" "$executable"
            cmp "$audited/effective.nml" effective.nml
            executable=$candidate/ramses_final3d
            printf '%s\n' 'RAR_QUMOND_REGRID_GUESS=1' >gravity.env
            extras+=(gravity.env "$candidate/artifacts.sha256")
        elif [[ $variant == save280 ]];then
            cmp effective.nml <(sed 's/^ foutput=1000000000$/ foutput=280/' "$audited/effective.nml")
            restore=$base/builds/g434_mask_replay_1798451
            cmp "$restore/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_mask_replay_1798451/artifacts.sha256")
            (cd "$restore";grep -Fxq G434_MASK_REPLAY_VERIFIED COMPLETE
             sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
            mkdir split
            cp "$restore"/{replay,replay.py} split/
            for file in g434_save280.py g434_verified_epoch.py;do
                git -C "$repo" show "$rev:provenance/tools/$file" >"$file"
            done
            extras+=(quota.txt "$restore/artifacts.sha256" split/replay split/replay.py g434_save280.py g434_verified_epoch.py)
        fi
        cmp "$census/verify.py" verify.py
        cp "$census/centers_276.csv" .
        baseline=$base/runs/g434_q279_minmod_SlWRncMP
        cmp "$baseline/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_q279_minmod_1794932/artifacts.sha256")
        (cd "$baseline"; grep -Fxq G434_Q279_MINMOD_DIAGNOSTIC_ONLY COMPLETE; sha256sum --strict --status -c artifacts.sha256)
        cmp minmod.json "$baseline/summary.json"
        cp "$baseline/rank_0.log" minmod.log
        cp "$baseline/recovery.json" minmod_recovery.json
        extras+=(minmod.log minmod_recovery.json)
        extras+=(centers_276.csv "$census/artifacts.sha256")
        cmp "$probe/expansion.f90" <(git -C "$repo" show "$rev:provenance/tools/g434_expansion.f90")
        cmp "$probe/patch.f90" <(git -C "$repo" show "$rev:provenance/tools/g434_patch.f90")
    else
        cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/g434_q279_minmod_1794932/effective.nml")
    fi
elif [[ $mode == sonic || $mode == follow ]];then
    probe=$base/builds/g434_track_1794943
    cmp "$probe/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_track_1794943/artifacts.sha256")
    (cd "$probe";grep -Fxq G434_TRACK_FIXTURE_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$ref";sha256sum --strict --status -c "$probe/original.sha256")
    if [[ $mode == follow ]];then
        prior_run=$base/runs/g434_q279_minmod_SlWRncMP
        grep -Fxq G434_Q279_MINMOD_DIAGNOSTIC_ONLY "$prior_run/COMPLETE"
        grep -Fxq 1794932 "$prior_run/job_id"
        (cd "$prior_run"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        cmp "$prior_run/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_q279_minmod_1794932/artifacts.sha256")
        cmp effective.nml <(sed 's/^ nstepmax=280$/ nstepmax=288/' "$prior_run/effective.nml")
        cp "$prior_run/summary.json" minmod.json
        grep -Fxq " riemann='hllc'" effective.nml
    else
        grep -Fxq " riemann='llf'" effective.nml
    fi
    executable=$probe/ramses_final3d
    git -C "$repo" show "$rev:provenance/tools/g434_qwork.py" >g434_qwork.py
    git -C "$repo" show "$rev:provenance/tools/g434_track.py" >track.py
    git -C "$repo" show "$rev:provenance/results/g434_cold_1794939/response.csv" >response.csv
    extras=(g434_qwork.py track.py response.csv "$probe/artifacts.sha256")
    if [[ $mode == follow ]];then extras+=(minmod.json);fi
fi
cp "$executable" .
cmp ramses_final3d "$executable"
nstep=$((276+steps))
for key in "slope_type=$slope" "nstepmax=$nstep" "nrestart=$((10#$index))" noutput=1 aout=1.1 tout=1.0d100 "foutput=$frequency" fbackup=1000000000 \
        cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. \
        use_mond=.true. use_fftw=.true. nsubcycle=6*1 levelmin=8 levelmax=13 abort_on_mg_nonconvergence=.true. \
        pressure_fix=.false. cooling=.true. metal=.true. haardt_madau=.true. eps_star=0.01 rt=.false. dust_mass_enabled=.false.;do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
if [[ $variant == save280 ]];then
    echo "Short QUMOND evolution $root/effective.nml. nrestart=6 nstepmax=284 noutput=1 aout=1.1 tout=1e100 foutput=280 fbackup=1e9. One HDF5 dump at step 280 (prior 15605397360 bytes), no backup. Budget $budget bytes with logs, free $free." | tee dump_policy.txt
else
    printf 'Group 434 diagnostic only, %s/effective.nml. nrestart=%d nstepmax=%d. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9; zero new dumps or backups. Linked prior only, historical dump 15605397360 bytes. Log budget %d bytes, free %d.\n' \
        "$root" "$((10#$index))" "$nstep" "$budget" "$free" | tee dump_policy.txt
fi
sha256sum "${extras[@]}" job.sbatch revision.txt verify.py check.py tests/*.py provenance/tools/*.py effective.nml dump_policy.txt \
    failure.json job_id reference.json ramses_final3d "$receipt/artifacts.sha256" "$ref/inputs.sha256" \
    "$stage/artifacts.sha256" "$build/artifacts.sha256" "$prior"/{COMPLETE,data_$index.h5} > inputs.sha256
cmp "$prior/COMPLETE" "$ref/$prior/COMPLETE"
grep -Fxq "2b6d4c00ad16044440b1af234c3e299719549b84f402391b6ddd51c38c85f637  $prior/data_00006.h5" inputs.sha256
test "$(df -B1 --output=avail .|tail -1)" -gt $((2*budget))
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT="$cap" RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_COOLING_LEVEL_SUMMARY=1
if [[ $variant == guess ]];then export RAR_QUMOND_REGRID_GUESS=1;fi
srun --mpi=pmi2 --ntasks=16 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' \
    bash -c 'printf "MPI rank %s on %s\n" "$SLURM_PROCID" "$(hostname -s)"; exec "$@"' _ \
    ./ramses_final3d effective.nml </dev/null > launcher.log 2>&1
shopt -s nullglob
outputs=(output_* backup_*)
if [[ $variant == save280 ]];then
    test "${outputs[*]}" = "$prior output_00007"
    grep -Fxq 00007 output_00007/COMPLETE
    sha256sum output_00007/{COMPLETE,info_00007.txt,data_00007.h5} >checkpoint.sha256
else
    test "${outputs[*]}" = "$prior"
fi
test "$(stat -c %s -- * "tests"/* "provenance/tools"/* "$prior"/* | awk '{s+=$1}END{print s+0}')" -lt "$budget"
awk '/^MPI rank / {print $3,$5}' rank_*.log|sort -n > placement.txt
diff -u <(seq 0 15) <(cut -d ' ' -f1 placement.txt)
test "$(awk '{print $2}' placement.txt|sort -u|wc -l)" -eq "$SLURM_JOB_NUM_NODES"
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
if grep -Eiq 'ERROR:|FATAL:|NaN/Inf detected|failed to converge|did not converge|composite .*failed|nonpositive raw|neg(_cells)?= *[1-9]' rank_*.log;then exit 1;fi
env -u LD_LIBRARY_PATH PYTHONPATH="$root/tests" "$py" -Bs provenance/tools/qumond_g434_sources.py audit rank_0.log \
    --adaptive --expected-steps "$steps" --timestep-cap "$cap" --resume-from reference.json > summary.json
env -u LD_LIBRARY_PATH "$py" -IsB verify.py "$mode"
sha256sum --strict --status -c inputs.sha256
products=()
if [[ $mode == patch || $mode == patchmc || $mode == expansion ]];then
    env -u LD_LIBRARY_PATH "$py" -IsB patch.py "$mode"
    products=(patch.json)
    if [[ $variant == guess ]];then
        awk '/RAR_QUMOND_REGRID_GUESS_V1/{if ($2!=276+n)exit 1;n++}END{if(n!=8)exit 1}' rank_0.log
    fi
elif [[ $mode == sonic || $mode == follow ]];then
    if [[ $mode == sonic ]];then
        grep -Fq 'MUSCL: minmod with sound speed velocity slope limit' rank_0.log
    fi
    env -u LD_LIBRARY_PATH "$py" -IsB track.py "$mode"
    products=(tracked.json)
fi
if [[ $variant == save280 ]];then
    (cd split; "$py" -IsB replay.py .. >flags.json)
    cmp split/centres.txt "$restore/centres.txt"
    env -u LD_LIBRARY_PATH "$py" -IsB g434_save280.py
    sha256sum --strict --status -c checkpoint.sha256 inputs.sha256
    sha256sum checkpoint.sha256 split/{centres.txt,reference.json,candidate.json,flags.json} job_id revision.txt effective.nml inputs.sha256 >split.sha256
    products+=(split.sha256)
fi
sha256sum "${products[@]}" inputs.sha256 summary.json recovery.json launcher.log placement.txt rank_*.log > artifacts.sha256
if [[ $variant == guess ]];then
    echo G434_EXPANSION_GUESS_DIAGNOSTIC_ONLY > COMPLETE
elif [[ $variant == save280 ]];then
    echo G434_SAVE280_DIAGNOSTIC_ONLY > COMPLETE
else
    echo "G434_Q279_${mode^^}_DIAGNOSTIC_ONLY" > COMPLETE
fi
