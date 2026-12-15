#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/paired_growth_from_1757725
root=$base/runs/paired_sonic_from_1757995
(cd "$old"
 echo '83886c52b0b4dba18d6a639b974219a21cfc59f8fb0ef6c5ff935a5dd0d09932  raw.sha256'|sha256sum --status -c
 sha256sum --status -c raw.sha256 inputs.sha256 stage.sha256)
(cd "$base/analysis/qumond_parent_spectra_1757442";sha256sum --status -c "$old/paired_inputs.sha256")
mkdir "$root"
cd "$root"
cp "$old/paired_inputs.sha256" .
cat > cases.txt <<'CASES'
name template branch steps dt slope
baseline lcdm lcdm 28 native 1
flat half lcdm 60 native 0
lcdm lcdm lcdm 60 native 9
half half lcdm 120 native 9
newtonian newtonian newtonian 68 0.02 9
qumond qumond qumond 68 0.02 9
newtonian_half newtonian_half newtonian 136 0.01 9
qumond_half qumond_half qumond 136 0.01 9
CASES
cat > policy.txt <<'POLICY'
Adiabatic z=49 startup. Target z=48.75,48.5,48 and 47. Compare gas growth, entropy and momentum/energy budgets. Baseline and flat reproduce previous shorter horizons. Identical 16/32 fixed AMR maps, no cooling, star formation, feedback, sinks, dust or radiation. No external field. No pressure fix.
No snapshot or backup. noutput=1 with aout=1.1 (z=-0.09091), tout=1e100, foutput=fbackup=1e9 with periodic step zero guard. Zero reachable dumps and bytes. Reserve 256 MiB for diagnostic files.
POLICY
while read -r name template br steps dt slope;do
    mkdir -p "$name/run"
    cp -a "$old/$template"/ic{4,5} "$name/"
    f="$name/run/effective.nml"
    sed -e "s/^ nstepmax=[0-9]*$/ nstepmax=$steps/" -e "/^ pressure_fix=.false.$/a\ slope_type=$slope" "$old/$template/run/effective.nml" > "$f"
    cmp <(sed '/^ nstepmax=/d; /^ slope_type=/d' "$f") <(sed '/^ nstepmax=/d' "$old/$template/run/effective.nml")
    grep -Fxq " slope_type=$slope" "$f"
    grep -Fxq " nstepmax=$steps" "$f"
    realpath "$f" >> paths.txt
    echo "$name"
    grep -E '^ (pic|use_mond|nstepmax|slope_type|noutput|aout|tout|foutput|fbackup|aexp_step_limit|cooling|hydro|t_star|sink|use_fftw|metal|rt|pressure_fix|dust_mass_enabled|levelmin|levelmax|abort_on_mg_nonconvergence)=' "$f"|xargs
done < <(tail -n +2 cases.txt)
sha256sum paired_inputs.sha256 paths.txt cases.txt policy.txt */run/effective.nml > stage.sha256
sha256sum stage.sha256
cat paths.txt
df -h "$base"
