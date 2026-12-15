#!/bin/bash
# Stage on Grammar before submission. Only create new namelists and inspect inputs.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/paired_z49_center_from_1757586
root=$base/runs/paired_growth_from_1757725
src=$base/analysis/qumond_parent_spectra_1757442
(cd "$old"
 echo '77ffba0c0c4b51d9203a26262c5124e08706c63d5f146d5e66fcdbcfb6311f9d  inputs.sha256' |sha256sum --status -c
 sha256sum --status -c inputs.sha256 raw.sha256 artifacts.sha256 stage.sha256
 grep -Fxq PAIRED_CENTERED_VERIFIED COMPLETE
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
(cd "$src";sha256sum --status -c "$old/paired_inputs.sha256")
prev=$base/runs/paired_growth_from_1757679
(cd "$prev"
 echo '17289c127515833ca9bc7e9767c02a82b4142ede4302f96650d90ecaeeb82d30  inputs.sha256' |sha256sum --status -c
 sha256sum -c --status inputs.sha256 stage.sha256
 grep -q 'nonpositive thermal energy' lcdm/run/run.log
 test -f REVIEW_REQUIRED)
mkdir "$root"
cd "$root"
cp "$old/paired_inputs.sha256" .
echo 'z=49 to 48.75, 48.5, 48. Compare gas on a common 16^3 mesh at fixed a. Adiabatic L4/5, nsubcycle=1. No stars, feedback, chemistry, cooling, BH, radiation or dust. No imposed external acceleration.' > policy.txt
echo 'noutput=1, aout=1.1 (z=-0.09091) only. tout=1e100, foutput=fbackup=1e9. Step-zero periodic guard. No scheduled output reached. Zero snapshots, backups and dump bytes. Reserve 128 MiB for diagnostics and 4 GiB for build.' >> policy.txt
echo 'name branch steps cap' > cases.txt
for run in lcdm half newtonian qumond newtonian_half qumond_half;do
    case "$run" in
    lcdm) br=lcdm;count=30;dt=native;;
    half) br=lcdm;count=60;dt=native;;
    *_half) br=${run%_half};count=68;dt=0.01;;
    *) br=$run;count=34;dt=0.02;;
    esac
    echo "$run $br $count $dt" >> cases.txt
    ref="$old/${run%_half}"
    mkdir -p "$run/run"
    cp -a "$ref"/ic{4,5} "$run/"
    f="$run/run/effective.nml"
    sed "s/^ nstepmax=1$/ nstepmax=$count/" "$ref/run/effective.nml" > "$f"
    if [[ $br == lcdm ]];then
        sed -i -e 's/^ aexp_step_limit=0.00075$/ aexp_step_limit=0.000375/' -e 's/^ aexp_step_limit=0.0015$/ aexp_step_limit=0.00075/' "$f"
    fi
    grep -Fxq " nstepmax=$count" "$f"
    cmp "$ref/run/effective.nml" <(sed -e "s/^ nstepmax=$count$/ nstepmax=1/" -e 's/^ aexp_step_limit=0.00075$/ aexp_step_limit=0.0015/' -e 's/^ aexp_step_limit=0.000375$/ aexp_step_limit=0.00075/' "$f")
    realpath "$f" >> paths.txt
    echo "$run"
    grep -E "^ (pic|nstepmax|aexp_step_limit|use_mond|noutput|aout|tout|foutput|fbackup|levelmin|levelmax|hydro|cooling|metal|t_star|rt|sink|dust_mass_enabled|abort_on_mg_nonconvergence|use_fftw)=" "$f" |xargs
done
sha256sum policy.txt cases.txt paths.txt paired_inputs.sha256 */run/effective.nml > stage.sha256
sha256sum stage.sha256
cat paths.txt cases.txt
df -h "$base"
