#!/bin/bash
# Stage fixed gas fields only. Run this script from the verified revision.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
build=${2:?build}
digest=${3:?inputs hash}
[[ $rev =~ ^[a-f0-9]{40}$ && $build =~ ^[0-9]+$ && $digest =~ ^[a-f0-9]{64}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_fft_stage.sh")
built=$base/builds/paired_fft_$build
parent=$base/runs/paired_dense_1760211
out=$base/runs/paired_fft_${build}_${rev:0:8}
(cd "$built"
 grep -Fxq FFT_BUILD_VERIFIED COMPLETE
 echo "$digest  inputs.sha256"|sha256sum -c --status
 sha256sum -c --status inputs.sha256
 git -C "$repo" diff --quiet "$(cat revision.txt)" "$rev" -- patch/lagRamses/qumond_composite{,_runtime}.f90
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
(cd "$parent"
 grep -Fxq DENSE_INPUTS_ONLY COMPLETE
 echo '586ac19dedcab475a96f55ee77f9b63301bca79e844b418faaf221362b8cc249  stage.sha256' |sha256sum -c --status
 sha256sum -c --status stage.sha256 builds.sha256 fields.sha256
 echo 'd1e56aa1d5925cb8634748c539d8afa3a2a5e67442b915f5fa428cd788f0d5fc  6/newtonian/raw.sha256'|sha256sum -c --status
 echo 'da57743f7f0a404c358c839a8e0ecf76f54b1b23b791ae66c901bac45eb6e876  6/qumond/raw.sha256'|sha256sum -c --status
 sha256sum --status -c 6/{newtonian,qumond}/{inputs,raw}.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
mkdir "$out"
cp "$0" "$out/stage.sh"
cd "$out"
echo "$rev" > revision.txt
echo "$built" > build.txt
cat > launch.txt <<EOF
Fixed hierarchy, adiabatic short evolution at z=49, 25 comoving Mpc/h periodic cube.
Identical gas ICs to validated 1760232 tasks 4,5 with cutoff 15. Omega_b=Omega_m=0.0493017.
GRAFIC deltab, three baryon velocity fields, fixed refinement, level 6 plus central level 7.
290816 leaves, 240000 grid capacity, no particles, constant dt 0.02, no subcycling.
Euler gamma 5/3, LLF, slope 9, pressure fix off. Isolate the force solver.
No cooling/heating, stars, feedback, metal evolution, sink/BH, dust, RT or external field.
One rank, FFT right preconditioner, original conservative subfaces and true residual 1e-9.
Two QUMOND updates before releasing the 68-update Newtonian and QUMOND pair.
noutput=1 aout=1.1 (z=-0.09091, unreachable), tout=1e100, foutput=fbackup=1000000000.
No reachable dumps or backups, total 0 bytes. Do not request a manual dump.
A hypothetical full hydro dump is of order 0.2 GiB from 290816 leaves with 18 hydro variables plus hierarchy and gravity.
Reserve 2 GiB for copies and diagnostics. Free bytes $free. No backup, no external dump request.
EOF
for key in gate newtonian qumond;do
    mkdir -p "$key/run"
    branch=$key
    n=68
    if [[ "$key" = gate ]];then branch=qumond;n=2;fi
    for l in 6 7;do ln -s "$parent/6/ic$l" "$key/ic$l";done
    f=$key/run/effective.nml
    src=$parent/6/$branch/run/effective.nml
    sed "s/^ nstepmax=68$/ nstepmax=$n/" "$src" > "$f"
    sed "s/^ nstepmax=$n$/ nstepmax=68/" "$f" | cmp - "$src"
    grep -Fxq " nstepmax=$n" "$f"
    realpath -e "$f" >> launch.txt
    grep -E '^ (cosmo|levelmin|levelmax|hydro|pic|poisson|use_fftw|gpu_fft|nstepmax|use_mond|noutput|aout|tout|foutput|fbackup|nsubcycle|ngridtot|nparttot|ic_refmap_fixed|abort_on_mg_nonconvergence|maxiter_fine|sink|metal|cooling|rt|dust_mass_enabled|t_star|eps_star)=' "$f"|xargs >> launch.txt
done
sha256sum "$built"/{inputs.sha256,source/bin/ramses_final3d} "$parent"/{stage.sha256,fields.sha256,6/{newtonian,qumond}/raw.sha256} > parents.sha256
sha256sum stage.sh revision.txt build.txt launch.txt parents.sha256 */run/effective.nml > stage.sha256
sha256sum --status -c stage.sha256 parents.sha256
cat launch.txt
echo "$out"
sha256sum stage.sha256
