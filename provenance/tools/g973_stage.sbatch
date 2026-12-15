#!/bin/bash
#SBATCH --job-name=rar-g973-stage
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g973_stage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g973_stage_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
ic=$base/initial_conditions/lcdm_g973_l12_1757119
build=$base/builds/g434_birth_1752438
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g973_stage.sbatch")
root=$base/runs/lcdm_g973_start_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
mkdir "$root"
cd "$root"
trap 'touch STAGE_FAILED' ERR
mkdir zoom
cp "$0" stage.sbatch
echo "$rev" > stage_revision.txt
ref=provenance/results/lcdm_g434_stellar_start_1752536
src=provenance/results/g973_ic_1757119
git -C "$repo" archive "$rev" provenance/tools/g973_start.py \
    provenance/tools/lcdm_g434_{density_floor_summary,metal_layout,metal_pair,startup_audit,stellar_history,trace_density,adaptive_start,headers,phase_check,reader_check,stellar_start}.py \
    provenance/tools/lcdm_compare_start_density_floors.py "$ref"/{ssp.sha256,zoom/effective.nml,recheck_1752793/run.log.gz} \
    "$src" provenance/results/g434_birth_1752438/{PAYLOAD.sha256,physics_sources.sha256} |tar -xf -
test ! -e "$ic/FAILED"
grep -Fxq DWARF_G973_INITIAL_CONDITIONS_ONLY "$ic/COMPLETE"
cmp "$src/artifacts.sha256" "$ic/artifacts.sha256"
cmp "$src/inputs.sha256" "$ic/inputs.sha256"
awk '$2 ~ /^ics\// {print}' "$src/artifacts.sha256" > zoom/selected_inputs.sha256
(cd "$ic" && sha256sum -c --status "$root/zoom/selected_inputs.sha256")
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    cmp PAYLOAD.sha256 "$root/provenance/results/g434_birth_1752438/PAYLOAD.sha256"
    cmp physics_sources.sha256 "$root/provenance/results/g434_birth_1752438/physics_sources.sha256"
    sha256sum -c --status PAYLOAD.sha256 physics_sources.sha256
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
    grep -Fxq 'source=56bc54a36985661b729756277967e01d8d52e9b9' revisions.txt
    grep -Fq -- '-DNENER=0 -DNVAR=18 -DSOLVER=hydro' physics_commands.txt
    for flag in USE_FFTW=1 USE_CUDA=0 SNRT=0 PHASE0_STELLAR_ENRICHMENT=1 RAR_POPIII=1;do grep -Fxq "$flag" build_options.txt;done
)
cp "$build"/{ramses_final3d,revisions.txt,PAYLOAD.sha256,build_options.txt} .
cp -r "$base/runs/lcdm_g434_stellar_start_1752802/ssp" .
sha256sum -c --status "$ref/ssp.sha256"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EB provenance/tools/g973_start.py stage "$ic" > stage.log
printf 'Group 973 z99 first coarse step, L8-12 inputs and L13 adaptive ceiling. No snapshots or backups. nstepmax=0 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. Expected dump bytes 0. Staging budget 2 GiB. free_bytes=%s\n%s/zoom/effective.nml\n' "$free" "$root" > output_policy.txt
sha256sum stage.sbatch stage_revision.txt output_policy.txt stage.log preflight.json ramses_final3d revisions.txt PAYLOAD.sha256 build_options.txt ssp/* \
    zoom/{effective.nml,selected_inputs.sha256} zoom/ic*/ic_pvar_0000{1,2,3} provenance/tools/*.py > stage.sha256
sha256sum -c --status stage.sha256
echo G973_STAGED_ONLY > STAGED
