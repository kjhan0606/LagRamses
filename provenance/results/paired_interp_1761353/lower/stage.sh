#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_interp_mesh_stage.sh")
reference=$base/analysis/paired_interp_compare_1761325
(cd "$reference";grep -Fxq RAR_INTERPOLATION_VERIFIED COMPLETE;sha256sum --status -c inputs.sha256 parents.sha256 artifacts.sha256)
old=$base/runs/paired_dual_from_1758466
(cd "$old"
 echo '799620437e27e8e95b70c11f661f02aae7d8b7d0afd4a27da65cba1c4546df2b  stage.sha256'|sha256sum --status -c
 sha256sum --status -c stage.sha256 parents.sha256 unit{16,32}/{inputs,raw}.sha256)
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 536870912
root=$base/runs/paired_interp_mesh_${rev:0:12}
mkdir "$root"
cp "$0" "$root/stage.sh"
cd "$root"
echo "$rev" > revision.txt
cat > policy.txt <<'POLICY'
Cross-check the 64/128 result at the two existing lower resolutions (16/32, 32/64). Each adiabatic preflight spans 2 steps before a 60 step test. Live CDM and gas at z49, original executables and fixed AMR hierarchy, beta=1, internal energy and momentum interpolation. LLF minmod, no cooling, feedback, metals, dust, RT or pressure floor. FFTW base and fine multigrid with mandatory convergence. No dump requested or reachable. One dummy aout=1.1 (z=-0.09091), tout=1e100, foutput=fbackup=1e9 with step-zero guard. Zero snapshot and backup bytes. Allow 512 MiB for four copies of the logs, IC force diagnostics, entropy samples and two executable copies.
POLICY
sha256sum "$reference/artifacts.sha256" "$old/stage.sha256" > parents.sha256
while read -r name level control steps build parent input beta;do
    test "$beta" = 1
    builtin=$base/builds/$build
    (cd "$builtin";sha256sum --status -c inputs.sha256)
    (cd "$base/$input";sha256sum --status -c "$base/runs/$parent/paired_inputs.sha256")
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$builtin/source/patch/lagRamses/amr_step.jaehyun.f90"
    cmp "$builtin/source/bin/ramses_final3d" "$old/$name/execution/ramses_final3d"
    cmp "$old/$name/raw.sha256" <(git -C "$repo" show "$rev:provenance/results/paired_dual64_1760123/small/$name/raw.sha256")
    echo "$name $level $build $parent $input" >> cases.txt
    sha256sum "$old/$name"/{raw.sha256,inputs.sha256,execution/ramses_final3d} "$builtin"/{inputs.sha256,revision.txt} "$base/runs/$parent/paired_inputs.sha256" >> parents.sha256
    for n in 2 60;do
        leaf=$name/n$n
        mkdir -p "$leaf/run"
        for ic in ic$level ic$((level+1));do
            test "$(realpath -e "$old/$name/$ic")" = "$base/$input/paired/lcdm/$ic"
            ln -s "$base/$input/paired/lcdm/$ic" "$leaf/$ic"
        done
        src=$old/$name/run/effective.nml
        f=$leaf/run/effective.nml
        sed -e "s/^ nstepmax=60$/ nstepmax=$n/" -e '/^&REFINE_PARAMS$/a\ interpol_var=1' "$src" > "$f"
        cmp "$src" <(sed -e "s/^ nstepmax=$n$/ nstepmax=60/" -e '/^ interpol_var=/d' "$f")
        for token in interpol_var=1 beta_fix=1.0d0 pressure_fix=.true. ic_refmap_fixed=.true. nstepmax="$n" levelmin="$level" levelmax="$((level+1))" noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 cosmo=.true. pic=.true. poisson=.true. hydro=.true. use_mond=.false. sink=.false. rt=.false. cooling=.false. metal=.false. t_star=0. dust_mass_enabled=.false. jeans_ncells=0. use_fftw=.true. abort_on_mg_nonconvergence=.true. slope_type=1 "riemann='llf'";do
            grep -Fxq " $token" "$f"
        done
        realpath "$f"|tee -a paths.txt
    done
done < <(grep '^unit' "$old/cases.txt")
test "$(wc -l < cases.txt)" = 2
sha256sum revision.txt stage.sh policy.txt cases.txt parents.sha256 paths.txt */n*/run/effective.nml > stage.sha256
cat cases.txt
df -h "$base"
sha256sum stage.sha256
