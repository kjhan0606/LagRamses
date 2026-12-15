#!/bin/bash
#SBATCH --job-name=rar-shock-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_shock_stage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_shock_stage_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shock_stage.sbatch")
built=$base/builds/paired_shear_1758589
verify_exe(){
    (cd "$built"
     grep -Fxq SHEAR_BUILD_READY COMPLETE
     grep -Fxq 227cf7dafb3ddf2ea4a24a4baa866f9d46c0b40d revision.txt
     echo 'dd3b743d6db1b77d308cd48a56fe17d8d108e4794ac5588548741ecbaeabc201  inputs.sha256'|sha256sum --status -c
     echo '6b19bf325c865d3c444f41aeede4faa4623015a40279499fcf6c03e7eb7dc017  source/bin/ramses_final3d'|sha256sum --status -c
     sha256sum --status -c inputs.sha256
     grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
     grep -Fq "error stop 'nonzero shear force'" source/patch/lagRamses/amr_step.jaehyun.f90
     grep -Fq 'e_trunc=beta_fix*d*max(div,3.0*hexp*dx)**2' source/patch/cuRamses/godunov_fine.kjhan.f90)
}
verify_exe
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 3221225472
root=$base/runs/paired_shock_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" stage.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/paired_shock_ic.py 'provenance/results/paired_shear_1758642/simulation/min*_advected/run/effective.nml' |tar xf -
cat > policy.txt <<'POLICY'
Planar collision and smooth translating shear in a periodic box at initial z=49. Only hydrodynamics is active. The analytic zero acceleration is checked on every cell. No self gravity, particles, cooling, stars, feedback, metals, dust, RT or Jeans floor. Fixed central refinement and gamma=5/3. Two short checks per energy setting and scale, with 2 and then 120 steps. One thread. No output or backup in either check. The dummy single output a=1.1 (z=-0.09091) and tout=1e100 are unreachable. foutput and fbackup are 10^9 with step-zero guard. No snapshots, zero dump bytes. Allow 3 GiB for inputs, small endpoint states, time series and copied executables. No production settings change.
POLICY
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/paired_shock_ic.py "$root/provenance/results/paired_shear_1758642/simulation"
sha256sum "$built"/{inputs.sha256,revision.txt,source/bin/ramses_final3d} > parents.sha256
find fields -type f -print0 |LC_ALL=C sort -z|xargs -0 sha256sum > fields.sha256
sha256sum parents.sha256 fields.sha256 */n*/run/effective.nml revision.txt paths.txt cases.txt stage.sbatch policy.txt provenance/tools/*.py provenance/results/paired_shear_1758642/simulation/*/run/effective.nml > stage.sha256
sha256sum --status -c stage.sha256 fields.sha256 parents.sha256
sha256sum stage.sha256
echo RAR_SHOCK_STAGED > COMPLETE
