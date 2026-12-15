#!/bin/bash
# Stage a matched 128/256 gas hierarchy after the 64/128 paired replay.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
build=${2:?build}
digest=${3:?build checksum}
cmpid=${4:?64 comparison}
cmpdigest=${5:?comparison checksum}
[[ $rev =~ ^[a-f0-9]{40}$ && $build =~ ^[0-9]+$ && $digest =~ ^[a-f0-9]{64}$ ]]
[[ $cmpid =~ ^[0-9]+$ && $cmpdigest =~ ^[a-f0-9]{64}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_fft128_stage.sh")
built=$base/builds/paired_fft128_$build
prior=$base/analysis/paired_fft_compare_$cmpid
out=$base/runs/paired_fft128_${build}_${rev:0:8}
(cd "$built"
 grep -Fxq FFT128_BUILD_AND_IC_READY COMPLETE
 echo "$digest  inputs.sha256"|sha256sum -c --status
 sha256sum -c --status inputs.sha256 fields.sha256 parents.sha256
 git -C "$repo" diff --quiet "$(cat solver.txt)" "$rev" -- . ':(exclude)provenance'
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
(cd "$prior"
 grep -Fxq FFT_COMPARISON_VERIFIED COMPLETE
 echo "$cmpdigest  artifacts.sha256" |sha256sum -c --status
 sha256sum -c --status artifacts.sha256 inputs.sha256 parents.sha256)
parent=$(cat "$prior/source.txt")
(cd "$parent";sha256sum -c --status stage.sha256 parents.sha256 {qumond,newtonian}/{artifacts,raw,inputs}.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
mkdir "$out"
cp "$0" "$out/stage.sh"
cd "$out"
echo "$rev" > revision.txt
echo "$built" > build.txt
echo "$parent" > reference.txt
cat > launch.txt <<EOF
Short gas test at z=49 on the 128/256 fixed hierarchy. One CPU rank on Grammar.
Matched 25 comoving Mpc/h periodic cube, 14146 signed modes, initial cutoff 15.
Omega_b=Omega_m=0.0493017. GRAFIC deltab, velbx, velby, velbz, central quarter refined.
2326528 leaves, 1920000 grid capacity, no particles. dt 0.02, no subcycling.
Adiabatic 18-variable Euler gas, gamma 5/3, LLF, slope 9, pressure fix off.
No cooling, UV, stars, feedback, sinks, metals, dust, RT, Jeans floor or external field.
One FFT preconditioned composite solve per Newtonian call and two for QUMOND. True residual 1e-9.
Two-step QUMOND preflight before releasing the matched 68-step gas histories.
noutput=1 aout=1.1 (z=-0.09091, unreachable), tout=1e100, foutput=fbackup=1000000000.
No reachable dumps or backups, projected total 0 bytes. A hypothetical dump is of order 1.6 GiB.
Reserve 4 GiB for diagnostics and copies. Free bytes $free. Do not request manual output.
EOF
for name in gate newtonian qumond;do
    mkdir -p "$name/run"
    for l in 7 8;do ln -s "$built/7/ic$l" "$name/ic$l";done
    f=$name/run/effective.nml
    sed -e 's|\.\./ic7|../ic8|' -e 's|\.\./ic6|../ic7|' \
        -e 's/levelmin=6/levelmin=7/' -e 's/levelmax=7/levelmax=8/' \
        -e 's/ngridtot=240000/ngridtot=1920000/' -e 's/=7\*/=8*/' "$parent/$f" > "$f"
    test "$(diff "$parent/$f" "$f" |grep -c '^> ')" = 8
    realpath -e "$f" >> launch.txt
    grep -E '^ (cosmo|levelmin|levelmax|hydro|pic|poisson|use_fftw|gpu_fft|nstepmax|use_mond|noutput|aout|tout|foutput|fbackup|nsubcycle|ngridtot|nparttot|ic_refmap_fixed|abort_on_mg_nonconvergence|maxiter_fine|sink|metal|cooling|rt|dust_mass_enabled|t_star|eps_star)=' "$f"|xargs >> launch.txt
done
sed 's/ nstepmax=2$/ nstepmax=68/' gate/run/effective.nml |cmp - qumond/run/effective.nml
sed 's/use_mond=.false./use_mond=.true./' newtonian/run/effective.nml |cmp - qumond/run/effective.nml
sha256sum "$built"/{inputs.sha256,source/bin/ramses_final3d} "$parent"/{stage.sha256,{newtonian,qumond}/raw.sha256} "$prior"/artifacts.sha256 > parents.sha256
sha256sum stage.sh *.txt parents.sha256 */run/effective.nml > stage.sha256
sha256sum --status -c stage.sha256 parents.sha256
cat launch.txt
echo "$out"
sha256sum stage.sha256
