#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/paired_sonic_from_1757995
built=$base/builds/paired_mesh_1758414
root=$base/runs/paired_mesh_from_1758414
(cd "$old"
 echo 'f367d38ede157da1a977e5f6d1ead1f1ef18bebc09db4203c24468c1297683df  raw.sha256'|sha256sum --status -c
 sha256sum --status -c raw.sha256 inputs.sha256 stage.sha256)
(cd "$built"
 grep -Fxq MESH_BUILD_AND_IC_READY COMPLETE
 echo '40cfce8115754ba2e2273f3388e45536f3d079147ec870835db4a14133227baa  inputs.sha256'|sha256sum --status -c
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
half lcdm 120 native 9
baseline lcdm 28 native 1
flat lcdm 60 native 0
CASES
cat > policy.txt <<'POLICY'
Adiabatic fixed 32/64 grid comparison with 16/32. Same parent modes, 16^3 analysis cells and clocks. Growth at z=48.75,48.5,48 and 47. Both controls stop near z=48. No cooling, stars, feedback, sinks, metal evolution, pressure fix, dust, radiation or external field. No dumps or backups. noutput=1, aout=1.1 (z=-0.09091), tout=1e100, foutput=fbackup=1e9. Zero reachable output, zero bytes of snapshots. Allocate 512 MiB for diagnostic files.
POLICY
while read -r name branch n dt slope;do
    mkdir -p "$name/run"
    ic=qumond
    if [[ $branch == lcdm ]];then ic=lcdm;fi
    for l in ic5 ic6;do ln -s "$built/paired/$ic/$l" "$name/$l";done
    f="$name/run/effective.nml"
    src="$old/$name/run/effective.nml"
    sed -e 's|initfile(1)=.*|initfile(1)='"'"'../ic5'"'"'|' -e 's|initfile(2)=.*|initfile(2)='"'"'../ic6'"'"'|' \
        -e 's/levelmin=4/levelmin=5/' -e 's/levelmax=5/levelmax=6/' -e 's/nsubcycle=3\*1/nsubcycle=6*1/' \
        -e 's/ngridtot=15000/ngridtot=60000/' -e 's/nparttot=10000/nparttot=150000/' \
        -e 's/nexpand=5\*0/nexpand=6*0/' -e 's/m_refine=5\*/m_refine=6*/' "$src" > "$f"
    grep -Fxq " slope_type=$slope" "$f"
    grep -Fxq " nstepmax=$n" "$f"
    grep -Fxq " initfile(1)='../ic5'" "$f"
    grep -Fxq " initfile(2)='../ic6'" "$f"
    realpath "$f" >> paths.txt
    echo "$name"
    grep -E '^ (pic|use_mond|nstepmax|slope_type|noutput|aout|tout|foutput|fbackup|aexp_step_limit|cooling|hydro|t_star|sink|use_fftw|metal|rt|pressure_fix|dust_mass_enabled|levelmin|levelmax|abort_on_mg_nonconvergence)=' "$f"|xargs
done < <(tail -n +2 cases.txt)
sha256sum inputs.sha256 paired_inputs.sha256 paths.txt cases.txt policy.txt */run/effective.nml > stage.sha256
sha256sum stage.sha256
cat paths.txt
df -h "$base"
