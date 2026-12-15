#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/paired_dual_from_1758466
audit=$base/analysis/mesh_audit_1758466
(cd "$audit"
 echo '3c39b9f7aa57be20a9f597cfcffdef9e6228670f08a3cb0e88f210b7a67d3346  artifacts.sha256'|sha256sum --status -c
 sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
mkdir "$root"
cd "$root"
cat > cases.txt <<'CASES'
name base template steps build parent inputs beta
zero16 4 baseline 60 paired_sonic_1758169 paired_sonic_from_1757995 analysis/qumond_parent_spectra_1757442 0
unit16 4 baseline 60 paired_sonic_1758169 paired_sonic_from_1757995 analysis/qumond_parent_spectra_1757442 1
zero32 5 baseline 60 paired_mesh_1758414 paired_mesh_from_1758414 builds/paired_mesh_1758414 0
unit32 5 baseline 60 paired_mesh_1758414 paired_mesh_from_1758414 builds/paired_mesh_1758414 1
CASES
cat > policy.txt <<'POLICY'
Short z49 adiabatic LCDM controls with live CDM. Use the existing CPU pressure_fix switch with minmod LLF. Compare beta=0 (negative conservative energy only) and beta=1 (diagnostic truncation scale). Match the archived 28 steps to z48, then extend to 60 steps past z47. No backups or snapshots. The future output schedule (noutput=1, aout=1.1 or z=-0.09091, tout=1e100) is unreachable. foutput=fbackup=1e9 and periodic step zero guard. Zero dump bytes and 256 MiB for diagnostics.
POLICY
while read -r name lev case n build parent inputs beta;do
    old=$base/runs/$parent
    built=$base/builds/$build
    (cd "$old";sha256sum --status -c stage.sha256)
    (cd "$built";sha256sum --status -c inputs.sha256)
    (cd "$base/$inputs";sha256sum --status -c "$old/paired_inputs.sha256")
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$built/source/patch/lagRamses/amr_step.jaehyun.f90"
    grep -Fq 'e_trunc=beta_fix*d*max(div,3.0*hexp*dx)**2' "$built/source/patch/cuRamses/godunov_fine.kjhan.f90"
    mkdir -p "$name/run"
    for l in "$lev" "$((lev+1))";do
        test "$(realpath -e "$old/$case/ic$l")" = "$base/$inputs/paired/lcdm/ic$l"
        ln -s "$base/$inputs/paired/lcdm/ic$l" "$name/ic$l"
    done
    f=$name/run/effective.nml
    sed -e "s/^ nstepmax=28$/ nstepmax=$n/" \
        -e "s/^ pressure_fix=.false.$/ pressure_fix=.true.\n beta_fix=$beta.0d0/" "$old/$case/run/effective.nml" > "$f"
    for setting in "beta_fix=$beta.0d0" "pressure_fix=.true." "nstepmax=$n" "riemann='llf'" slope_type=1;do
        grep -Fxq " $setting" "$f"
    done
    cmp "$old/$case/run/effective.nml" <(sed -e "s/^ nstepmax=$n$/ nstepmax=28/" -e '/^ beta_fix=/d' -e 's/^ pressure_fix=.true.$/ pressure_fix=.false./' "$f")
    sha256sum "$built"/{inputs.sha256,source/bin/ramses_final3d} "$old"/{paired_inputs.sha256,stage.sha256,"$case/run/effective.nml"} >> parents.sha256
    realpath "$f" >> paths.txt
    echo "$name"
    grep -E '^ (pic|use_mond|nstepmax|slope_type|noutput|aout|tout|foutput|fbackup|aexp_step_limit|cooling|hydro|t_star|sink|use_fftw|metal|rt|beta_fix|pressure_fix|dust_mass_enabled|levelmin|levelmax|abort_on_mg_nonconvergence|riemann)=' "$f"|xargs
done < <(tail -n +2 cases.txt)
sha256sum parents.sha256 paths.txt cases.txt policy.txt */run/effective.nml > stage.sha256
sha256sum stage.sha256
cat paths.txt
df -h "$base"
