#!/bin/bash
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/paired_dual_mass_1760088
old=$base/runs/paired_dual64_from_1760079
diag=$base/runs/lcdm_grid64_links_1759279
(cd "$diag"
 echo '4e4eddc87b7a537eceab140edfaeb33962f46d72fa5a9c6c0815ac02520d77ad  raw.sha256'|sha256sum --status -c
 sha256sum --status -c raw.sha256 inputs.sha256
 grep -aFq RAR_CDM_EXACT_V2 execution/ramses_final3d
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
(cd "$old"
 echo '6deb20461046b8bc48217861a34a2b05ee9ee2795e897f1984213e42c0c40a60  stage.sha256'|sha256sum --status -c
 echo '5b107929264604603ac6270ed679725dc98f1c6de34cf6dbf5e95393feeee18c  unit64/raw.sha256'|sha256sum --status -c
 echo 'ede567cd1c5eabb3923ae626f4cda1712dc7e5c38157a688bfde13012ed53d83  zero64/raw.sha256'|sha256sum --status -c
 sha256sum -c --status stage.sha256 parents.sha256 {unit,zero}64/{inputs,raw}.sha256)
mkdir "$root"
cd "$root"
cp "$old/cases.txt" .
echo 'Short 60 step mass and child particle list validation. No snapshots or backups. Future noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dump bytes and 256 MiB diagnostic budget.' > policy.txt
sha256sum "$diag"/{inputs.sha256,raw.sha256,execution/ramses_final3d} "$old"/*64/{inputs.sha256,raw.sha256,run/effective.nml} > parents.sha256
for name in zero64 unit64;do
   mkdir -p "$name/run"
   for l in ic6 ic7;do
       test "$(realpath -e "$old/$name/$l")" = "$base/builds/paired_grid64_1758659/paired/lcdm/$l"
       ln -s "$(realpath -e "$old/$name/$l")" "$name/$l"
   done
   f=$name/run/effective.nml
   cp "$old/$f" "$f"
   cmp "$old/$f" "$f"
   realpath "$f"|tee -a paths.txt
   grep -E '^ (nstepmax|levelmin|levelmax|cosmo|hydro|poisson|pic|pressure_fix|beta_fix|noutput|aout|tout|foutput|fbackup|use_fftw|cooling|sink|metal|rt|t_star|riemann|slope_type|abort_on_mg_nonconvergence)=' "$f"|xargs
done
sha256sum cases.txt policy.txt paths.txt parents.sha256 */run/effective.nml > stage.sha256
sha256sum stage.sha256
df -h "$base"
