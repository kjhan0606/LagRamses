#!/bin/bash
#SBATCH --job-name=rar-wave-stage
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_stage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_stage_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_stage.sbatch")
built=$base/builds/paired_stream_1761604
verify_exe(){
    (cd "$built"
     grep -Fxq STREAM_BUILD_READY COMPLETE
     grep -Fxq ed89b7612ca10a420b7b1642fb76b024784bac20 revision.txt
     echo '4b547b8445af23914a1a69887f387bcfc5887f4d8f539a3fb6480b0a95f30b64  inputs.sha256'|sha256sum --status -c
     echo 'f75712f2a4b88dee89d323a530de6d849ca961d104453ac26f2cb66f665d9b58  source/bin/ramses_final3d'|sha256sum --status -c
     sha256sum --status -c inputs.sha256
     grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
     grep -Fq "error stop 'nonzero shear force'" source/patch/lagRamses/amr_step.jaehyun.f90
     grep -Fq 'e_trunc=beta_fix*d*max(div,3.0*hexp*dx)**2' source/patch/cuRamses/godunov_fine.kjhan.f90)
}
verify_exe
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 4294967296
root=$base/runs/paired_stream_planes_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" stage.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/{paired_shock_ic,paired_stream_ic}.py |tar xf -
template=$base/runs/paired_shock_1761437/collision_32_2_b0/n120/run/effective.nml
cat > policy.txt <<'POLICY'
Planar collision and smooth translating shear in a periodic box at initial z=49. Only hydrodynamics is active. The analytic zero acceleration is checked on every cell. No self gravity, particles, cooling, stars, feedback, metals, dust, RT or Jeans floor. Fixed central refinement and gamma=5/3. Two short checks per energy setting and scale, with 2 and then 240 steps. One thread. No output or backup in either check. The dummy single output a=1.1 (z=-0.09091) and tout=1e100 are unreachable. foutput and fbackup are 10^9 with step-zero guard. No snapshots, zero dump bytes. Allow 4 GiB for inputs, small endpoint states, time series and copied executables. No production settings change. Transfer internal energy with momentum. Use LLF minmod, HLLC minmod and HLLC monotonized central with beta=1e-4 on both meshes. The auxiliary threshold corresponds to a specific internal energy below the square of one per cent of the larger cell velocity scale. Compare with beta=1 LLF minmod in collisions. Measure entropy against both continuum and matched averages at b=3/16. Measure shear heat, velocity error and total energy separately. Match caps on expansion increments to 0.000375. Do not compare at unequal epochs.
POLICY
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/paired_stream_ic.py "$template"
sha256sum "$template" "$built"/{inputs.sha256,revision.txt,source/bin/ramses_final3d} > parents.sha256
find fields -type f -print0 |LC_ALL=C sort -z|xargs -0 sha256sum > fields.sha256
sha256sum parents.sha256 fields.sha256 */n*/run/effective.nml revision.txt paths.txt cases.txt stage.sbatch policy.txt provenance/tools/*.py > stage.sha256
sha256sum --status -c stage.sha256 fields.sha256 parents.sha256
sha256sum stage.sha256
echo RAR_STREAM_STAGED > COMPLETE
