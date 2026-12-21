#!/bin/bash
#SBATCH --job-name=rar-zoom-gas-predict
#SBATCH --partition=normal
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_gas_predictor_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_gas_predictor_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/zoom_gas_predictor.sbatch)
build=$base/builds/peak_delta_build_1804913
fixture=$base/runs/zoom_q_aout_1804892
(cd "$build"; grep -Fxq DELTA_BUILD_VERIFIED COMPLETE; sha256sum --status --strict -c artifacts.sha256 inputs.sha256)
cmp "$build/qumond_composite_runtime.f90" <(show patch/lagRamses/qumond_composite_runtime.f90)
(cd "$fixture"; grep -Fxq QUMOND_MATCHED_AOUT_RESTART_VERIFIED COMPLETE; sha256sum --status --strict -c artifacts.sha256 inputs.sha256)
cmp "$fixture/runtime.sh" <(show provenance/tools/zoom_hydro_runtime.sh)
out=$base/runs/zoom_gas_predictor_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for file in peak_delta_pair.py zoom_gas_predictor.py; do show "provenance/tools/$file" >"$file"; done
cp "$fixture/runtime.sh" .
cp "$build/ramses_final3d" .
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt 2147483648
sample=${2:?comparison}
echo "$sample" >sample.txt
if [[ $sample == early || $sample == stars ]]; then
    test "$SLURM_NTASKS" = 4
    stellar=$base/runs/qumond_mpi_stellar_1763138
    (cd "$stellar"; grep -Fxq RAR_QUMOND_MPI_STELLAR_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256
     sha256sum ic{3,4,5}/* ranks_4/ssp/*) >fixture.sha256
    echo '305fff303be25db65c6ee500b0acdf4165353a2e42a1c7b56168d642022e50b9  fixture.sha256' | sha256sum --strict --status -c -
    ln -s "$stellar"/ic{3,4,5} "$stellar/ranks_4/ssp" .
    show provenance/results/peak_delta_pair_1798211/stellar.nml >effective.nml
    steps=8
    cap=0.02
    sink=.false.
    if [[ $sample == early ]]; then
        sed -i 's/^ n_star=0.01$/ n_star=1.0/;s/^ del_star=0.$/ del_star=200./' effective.nml
        grep -Fxq ' n_star=1.0' effective.nml
    fi
else
    test "$SLURM_NTASKS" = 2
    sink=.true.
    ln -s "$fixture"/{ic3,ic4,ic5,ssp} .
    sed -e 's/^ nstepmax=8$/ nstepmax=32/' -e 's/^ aout=.020003$/ aout=1.1/' -e 's/^ match_aout=.true.$/ match_aout=.false./' "$fixture/fresh/effective.nml" >effective.nml
    # Match the hydro solver and slope limiter of the actual G451 zoom.
    prod=$base/runs/g451_first_q_1801737
    (cd "$prod"; grep '  effective.nml$' inputs.sha256 | sha256sum --strict --status -c -)
    sed -i "/^ riemann='llf'$/c\ slope_type=1\n riemann='hllc'" effective.nml
    for setting in "riemann='hllc'" slope_type=1 pressure_fix=.false. courant_factor=0.4 gamma=1.6666666666666667; do
        grep -Fxq " $setting" "$prod/effective.nml"
        grep -Fxq " $setting" effective.nml
    done
    case $sample in
        pre_failure)
            steps=5
            cap=0.0425
            sed -i 's/^ nstepmax=32$/ nstepmax=5/' effective.nml ;;
        constant)
            steps=32
            cap=0.010625
            sed -i 's/^ slope_type=1$/ slope_type=0/' effective.nml
            grep -Fxq ' slope_type=0' effective.nml ;;
        *) exit 2 ;;
    esac
fi
for setting in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 nstepmax=$steps interpol_type=0 hydro=.true. metal=.true. cooling=.true. sink=$sink rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.; do
    grep -Fxq " $setting" effective.nml
done
for mode in original remap history; do
    mkdir "$mode"
    cp effective.nml "$mode/"
    echo "Gas evolution $sample $out/$mode/effective.nml, $steps steps at dt <= $cap. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps or backups. 2 GiB total diagnostic budget. Free $free bytes." >>policy.txt
done
sha256sum job.sbatch revision.txt sample.txt *.py runtime.sh ramses_final3d effective.nml */effective.nml "$build/artifacts.sha256" "$fixture/inputs.sha256" >inputs.sha256
if [[ $sink == .true. ]]; then
    failed=$base/runs/zoom_gas_predictor_1805007/original
    grep -q 'godunov+sync lev= 6' "$failed/rank_1.log"
    ln -s "$failed/gravity_kicks_00025_rank00002.tsv" failed_kick.tsv
    sha256sum failed_kick.tsv >>inputs.sha256
else
    sha256sum fixture.sha256 >>inputs.sha256
fi
model=q
source runtime.sh
if [[ $sink == .true. ]]; then
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.001953125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.001953125
else
    unset RAR_QUMOND_SINK_SOURCES RAR_QUMOND_FRESH_SINK RAR_QUMOND_SEQUENTIAL_SEED RAR_QUMOND_ZOOM_TRACER
    unset RAR_NATIVE_PARTICLE_CLOUD_WIDTH RAR_NATIVE_SINK_CLOUD_WIDTH
fi
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_EVOLVE_DT=$cap
export RAR_QUMOND_GRAVITY_KICKS=1
for mode in original remap history; do
    cd "$out/$mode"
    if [[ $mode == remap ]]; then export RAR_QUMOND_REGRID_GUESS=1 RAR_QUMOND_REGRID_SECANT=1; fi
    if [[ $mode == history ]]; then export RAR_QUMOND_REGRID_GAS_HISTORY=1; fi
    srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null
    grep -q 'Run completed' rank_0.log
    if grep -Eiq 'ERROR:|FATAL:|failed to converge|did not converge|MPI_ABORT|NaN/Inf detected|ERROR in solve_cooling|Too many iterations in solve_cooling' rank_*.log; then exit 1; fi
    shopt -s nullglob
    outputs=(output_* backup_*)
    test "${#outputs[@]}" = 0
done
cd "$out"
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_gas_predictor.py >result.json
sha256sum --strict --status -c inputs.sha256
sha256sum */rank_*.log */*_leaf.tsv >fields.sha256
sha256sum inputs.sha256 fields.sha256 policy.txt result.json revision.txt job.sbatch >artifacts.sha256
echo ZOOM_GAS_PREDICTOR_VERIFIED >COMPLETE
