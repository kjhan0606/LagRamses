#!/bin/bash
# Replay the exact failed step and vary only spatial reconstruction.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/paired_growth_from_1757725
root=$base/runs/lcdm_thermal_from_1757779
(cd "$parent"
 echo '83886c52b0b4dba18d6a639b974219a21cfc59f8fb0ef6c5ff935a5dd0d09932  raw.sha256' |sha256sum --status -c
 sha256sum --status -c raw.sha256 inputs.sha256 stage.sha256
 grep -q 'nonpositive thermal energy' lcdm/run/run.log)
mkdir "$root"
cd "$root"
cp "$parent/paired_inputs.sha256" .
for name in minmod flat;do
    mkdir -p "$name/run"
    cp -a "$parent/lcdm"/ic{4,5} "$name/"
    f=$name/run/effective.nml
    sed 's/^ nstepmax=30$/ nstepmax=29/' "$parent/lcdm/run/effective.nml" > "$f"
    if [[ $name == flat ]];then sed -i '/^ pressure_fix=.false.$/a\ slope_type=0' "$f";fi
    diff -U0 "$parent/lcdm/run/effective.nml" "$f" || test $? = 1
    realpath "$f" >> paths.txt
    grep -E '^ (nstepmax|aexp_step_limit|noutput|aout|tout|foutput|fbackup|use_mond|pic|hydro|pressure_fix|slope_type|cooling|t_star|rt|sink|metal|dust_mass_enabled|levelmin|levelmax|use_fftw|abort_on_mg_nonconvergence)=' "$f"|xargs
done
echo 'Diagnostic of a known thermal failure. Adiabatic LCDM 29 updates, no pressure correction, no sources. No dumps or backups. noutput=1 aout=1.1 z=-0.09091 tout=1e100 foutput=fbackup=1e9. Zero reachable snapshot bytes. Reserve 128 MiB for diagnostics and 4 GiB for build.' > policy.txt
sha256sum paths.txt policy.txt paired_inputs.sha256 */run/effective.nml > stage.sha256
sha256sum stage.sha256
cat paths.txt
df -h "$base"
