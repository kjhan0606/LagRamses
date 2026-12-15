#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/paired_mesh_from_1758414
built=$base/builds/paired_grid64_1758659
root=$base/runs/paired_grid64_from_1758659
(cd "$old"
 echo 'c14bdc3900371b38afebfb18625cfad73620aa5c9e6fafa26a9f3b7a6d9753ce  stage.sha256'|sha256sum --status -c
 sha256sum --status -c stage.sha256)
(cd "$built"
 grep -Fxq GRID64_BUILD_AND_IC_READY COMPLETE
 echo 'c0b01a8ec7f414aedb01185ef48641b678cb0079109b3ba24abcb928cda9d70b  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256 paired_inputs.sha256
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
mkdir "$root"
cd "$root"
cp "$built"/{paired_inputs.sha256,inputs.sha256} .
cat > cases.txt <<'CASES'
name branch steps dt slope
lcdm lcdm 60 native 9
newtonian newtonian 68 0.02 9
qumond qumond 68 0.02 9
CASES
cat > policy.txt <<'POLICY'
Adiabatic fixed 64/128 grid comparison with 16/32 and 32/64. Same parent modes, 16^3 analysis cells and clocks. Growth at z=48.75,48.5,48 and 47. No cooling, stars, feedback, sinks, metal evolution, pressure fix, dust, radiation or external field. No dumps or backups. noutput=1, aout=1.1 (z=-0.09091), tout=1e100, foutput=fbackup=1e9. Zero reachable output, zero bytes of snapshots. Allocate 1 GiB for diagnostic files.
POLICY
while read -r name branch n dt slope;do
    mkdir -p "$name/run"
    ic=qumond
    if [[ $branch == lcdm ]];then ic=lcdm;fi
    for l in ic6 ic7;do ln -s "$built/paired/$ic/$l" "$name/$l";done
    f="$name/run/effective.nml"
    src="$old/$name/run/effective.nml"
    sed -e 's|initfile(1)=.*|initfile(1)='"'"'../ic6'"'"'|' -e 's|initfile(2)=.*|initfile(2)='"'"'../ic7'"'"'|' \
        -e 's/levelmin=5/levelmin=6/' -e 's/levelmax=6/levelmax=7/' -e 's/nsubcycle=6\*1/nsubcycle=7*1/' \
        -e 's/ngridtot=60000/ngridtot=240000/' -e 's/nparttot=150000/nparttot=750000/' \
        -e 's/nexpand=6\*0/nexpand=7*0/' -e 's/m_refine=6\*/m_refine=7*/' "$src" > "$f"
    grep -Fxq " slope_type=$slope" "$f"
    grep -Fxq " nstepmax=$n" "$f"
    grep -Fxq " initfile(1)='../ic6'" "$f"
    grep -Fxq " initfile(2)='../ic7'" "$f"
    realpath "$f" >> paths.txt
    echo "$name"
    grep -E '^ (pic|use_mond|nstepmax|slope_type|noutput|aout|tout|foutput|fbackup|aexp_step_limit|cooling|hydro|t_star|sink|use_fftw|metal|rt|pressure_fix|dust_mass_enabled|levelmin|levelmax|abort_on_mg_nonconvergence)=' "$f"|xargs
done < <(tail -n +2 cases.txt)
sha256sum inputs.sha256 paired_inputs.sha256 paths.txt cases.txt policy.txt */run/effective.nml > stage.sha256
sha256sum stage.sha256
cat paths.txt
df -h "$base"
