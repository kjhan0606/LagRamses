#!/bin/bash
# The originally registered endpoint is z=48. Keep failures after that
# endpoint in the evidence and probe the spatial transport at fixed dt.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
src=$base/runs/paired_growth_from_1757725
root=$base/runs/paired_growth_from_1757779
(cd "$src"
 echo '83886c52b0b4dba18d6a639b974219a21cfc59f8fb0ef6c5ff935a5dd0d09932  raw.sha256' |sha256sum --status -c
 sha256sum -c --status raw.sha256 inputs.sha256 stage.sha256
 for br in lcdm half;do grep -q 'nonpositive thermal energy' "$br/run/run.log";done
 for br in qumond newtonian qumond_half newtonian_half;do grep -Fxq "$br DONE" status.txt;done)
mkdir "$root"
cd "$root"
cp "$src"/{policy.txt,paired_inputs.sha256} .
echo "Stop the two default LCDM runs at 28/56 steps to bracket the original z=48. Keep the original 60/68 step limits in the spatial reconstruction tests. Never use the failed extensions as successful runs." >> policy.txt
echo "name branch steps cap" > cases.txt
for run in lcdm half lcdm_flat lcdm_multidim newtonian_flat qumond_flat;do
    dt=native
    case "$run" in
        lcdm) orig=lcdm;n=28;;
        half) orig=half;n=56;;
        lcdm_*) orig=half;n=60;;
        *) orig=${run%_flat}_half;n=68;dt=0.01;;
    esac
    br=${run%_*}
    if [[ $br == half ]];then br=lcdm;fi
    echo "$run $br $n $dt" >> cases.txt
    mkdir -p "$run/run"
    cp -a "$src/$orig"/ic{4,5} "$run/"
    f="$run/run/effective.nml"
    sed "s/^ nstepmax=[0-9]*$/ nstepmax=$n/" "$src/$orig/run/effective.nml" > "$f"
    case "$run" in
        *_flat) sed -i '/^ pressure_fix=.false.$/a\ slope_type=0' "$f";;
        *_multidim) sed -i '/^ pressure_fix=.false.$/a\ slope_type=3' "$f";;
    esac
    diff -U0 "$src/$orig/run/effective.nml" "$f" || test $? = 1
    realpath "$f" >> paths.txt
    grep -E "^ (pic|nstepmax|aexp_step_limit|use_mond|noutput|aout|tout|foutput|fbackup|levelmin|levelmax|hydro|cooling|metal|t_star|rt|sink|dust_mass_enabled|abort_on_mg_nonconvergence|use_fftw|slope_type|pressure_fix)=" "$f" | xargs
done
sha256sum policy.txt cases.txt paths.txt paired_inputs.sha256 */run/effective.nml > stage.sha256
sha256sum stage.sha256
cat paths.txt cases.txt
df -h "$base"
