#!/bin/bash
#SBATCH --job-name=rar-dense-faces
#SBATCH --partition=normal
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_flux_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_flux_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/zoom_dense_flux.sbatch)
d=$base/builds/peak_morton_1793431
delta=$base/builds/peak_delta_build_1804913
prior=$base/runs/zoom_gas_predictor_1805007
fixture=$base/runs/zoom_q_aout_1804892
ref=provenance/results/zoom_gas_predictor_1805016/1805007
out=$base/runs/zoom_dense_flux_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show provenance/tools/zoom_dense_flux.py >zoom_dense_flux.py
cmp "$prior/inputs.sha256" <(show "$ref/inputs.sha256")
(cd "$prior"; sha256sum --strict --status -c inputs.sha256)
(cd "$fixture"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$delta"; grep -Fxq DELTA_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$d"; grep -Fxq WIDE_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256 objects.sha256)
cmp "$delta/qumond_composite_runtime.f90" <(show patch/lagRamses/qumond_composite_runtime.f90)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$d/source/patch/lagRamses/amr_step.jaehyun.f90"
cp "$delta/amr_index.h" .
cp "$d/source/patch/cuRamses/godunov_fine.kjhan.f90" .
cmp godunov_fine.kjhan.f90 <(show patch/cuRamses/godunov_fine.kjhan.f90)
cmp "$prior/runtime.sh" <(show provenance/tools/zoom_hydro_runtime.sh)
cp "$prior/runtime.sh" .
ln -s "$fixture"/{ic3,ic4,ic5,ssp} .
mkdir run
cp "$prior/original/effective.nml" run/
cmp run/effective.nml <(show "$ref/effective.nml")
for setting in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 nstepmax=32 slope_type=1 interpol_type=0 hydro=.true. metal=.true. cooling=.true. sink=.true. rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.; do
    grep -Fxq " $setting" run/effective.nml
done
free=$(df -B1 --output=avail . |tail -1)
test "$free" -gt 2147483648
echo "Dense gas failure replay $out/run/effective.nml. At most 32 updates at dt <= 0.010625. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps or backups. 2 GiB budget. Free $free bytes." >policy.txt
model=q
source runtime.sh
mpiifx --version >compiler.txt
cmp compiler.txt "$delta/compiler.txt"
python_bin=/home/kjhan/miniconda3/bin/python
"$python_bin" -IsB zoom_dense_flux.py build "$d" "$delta" >commands.txt
sha256sum job.sbatch revision.txt runtime.sh zoom_dense_flux.py compiler.txt commands.txt amr_index.h godunov_fine.kjhan.f90 ramses_final3d run/effective.nml "$prior/inputs.sha256" "$d/objects.sha256" "$delta/artifacts.sha256" >inputs.sha256
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.001953125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.001953125
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_EVOLVE_DT=0.010625 RAR_QUMOND_GRAVITY_KICKS=1
cd run
code=0
srun --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null || code=$?
echo "$code" >step_exit.txt
test "$code" != 0
grep -q 'godunov+sync lev= 6' rank_1.log
grep -q 'nonpositive raw evolving gas internal energy' rank_1.log
if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR in solve_cooling|Too many iterations in solve_cooling' rank_*.log; then exit 1; fi
shopt -s nullglob
outputs=(output_* backup_*)
test "${#outputs[@]}" = 0
cmp gravity_kicks_00025_rank00002.tsv <(show "$ref/gravity_kicks_00025_rank00002.tsv")
cd "$out"
env -u LD_LIBRARY_PATH "$python_bin" -IsB zoom_dense_flux.py analyse >result.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 policy.txt result.json revision.txt run/{step_exit.txt,faces.tsv,rank_*.log,gravity_kicks_00025_rank00002.tsv,composite_epoch_00051_rank00002_leaf.tsv} >artifacts.sha256
echo EXPECTED_DENSE_FAILURE_REPRODUCED >COMPLETE
