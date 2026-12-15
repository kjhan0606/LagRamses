#!/bin/bash
# Prepare the existing 64/128 live-CDM fixture with a common weaker dual-energy threshold.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_cdm_stage.sh")
old=$base/runs/paired_dual_mass_1760088
diag=$base/runs/lcdm_grid64_links_1759279
in=$base/builds/paired_grid64_1758659
root=$base/runs/paired_stream_cdm_${rev:0:12}
(cd "$old"
 echo '3985325f5de7b94eda2bc00363ba1f4bc7827171a4cc1c9d166062b7701153e7  stage.sha256' |sha256sum --status -c
 echo 'e359f90137542fa371c0d093aeecd48683f867e12e09417e1f133a1935d033b4  unit64/raw.sha256' |sha256sum --status -c
 echo 'd541dca435181aeea4589c347cd5332fca548dc9035c03723dfcadbbd0a35fa4  zero64/raw.sha256' |sha256sum --status -c
 sha256sum --status -c stage.sha256 parents.sha256 {unit,zero}64/{raw,inputs}.sha256)
(cd "$diag"
 echo '4e4eddc87b7a537eceab140edfaeb33962f46d72fa5a9c6c0815ac02520d77ad  raw.sha256'|sha256sum --status -c
 sha256sum --status -c raw.sha256 inputs.sha256
 grep -Fxq af63316e69ff14d05512172f5203eca406f89db2 revision.txt
 grep -aFq RAR_CDM_EXACT_V2 execution/ramses_final3d
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
 grep -Fq 'integer ::interpol_var=0' source/patch/cuRamses/hydro_parameters.f90
 grep -Fq 'if(interpol_var==1 .or. interpol_var==2)then' source/patch/cuRamses/interpol_hydro.kjhan.f90)
(cd "$in";sha256sum --status -c inputs.sha256 paired_inputs.sha256)
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
mkdir "$root"
cp "$0" "$root/stage.sh"
cd "$root"
echo "$rev" > revision.txt
cat > policy.txt <<'POLICY'
Short adiabatic z49 diagnostic with live CDM and a fixed central AMR region. One rank. Use the original executable from 1759331 with the precise inventory. Base 64 and fine 128, 290816 leaves. LLF minmod with auxiliary thermal evolution, gamma 5/3. Fix beta=1e-4 and transfer momentum and internal energy. Compare LLF minmod, HLLC minmod and HLLC monotonized central reconstruction against the same initial force. Keep restriction and prolongation coupled as in the existing solver.
Read both GRAFIC levels, fixed refinement, no jeans or stellar pressure floor. No cooling, heating, stars, AGN, metal enrichment, dust, RT or MOND. FFTW base gravity, multigrid fine, abort on nonconvergence. First run two steps and check each case before its 60-step run.
No scheduled or periodic dumps. noutput=1 dummy aout=1.1 (z=-0.09091), tout=1e100, foutput=fbackup=1e9 with a step-zero guard. No snapshots or backups, zero dump bytes. Allow 2 GiB total for six run directories, including 65 MiB of measured diagnostics each and executable copies. No production changes.
POLICY
sha256sum "$diag"/{inputs.sha256,raw.sha256,execution/ramses_final3d,revision.txt,build_options.txt} "$old"/{stage.sha256,*64/raw.sha256,*64/run/effective.nml} "$in"/{inputs.sha256,paired_inputs.sha256} > parents.sha256
while read -r name solver slope;do
    echo "$name unit 1 1d-4" >> cases.txt
    for n in 2 60;do
        leaf=$name/n$n
        mkdir -p "$leaf/run"
        for ic in ic6 ic7;do
            test "$(realpath -e "$old/unit64/$ic")" = "$in/paired/lcdm/$ic"
            ln -s "$in/paired/lcdm/$ic" "$leaf/$ic"
        done
        src=$old/unit64/run/effective.nml
        f=$leaf/run/effective.nml
        sed -e "s/^ nstepmax=60$/ nstepmax=$n/" -e '/^&REFINE_PARAMS$/a\ interpol_var=1' \
            -e "s/^ slope_type=1$/ slope_type=$slope/" -e "s/^ riemann='llf'$/ riemann='$solver'/" \
            -e 's/^ beta_fix=1\.0d0$/ beta_fix=1d-4/' "$src" > "$f"
        cmp "$src" <(sed -e "s/^ nstepmax=$n$/ nstepmax=60/" -e '/^ interpol_var=/d' \
            -e "s/^ slope_type=$slope$/ slope_type=1/" -e "s/^ riemann='$solver'$/ riemann='llf'/" \
            -e 's/^ beta_fix=1d-4$/ beta_fix=1.0d0/' "$f")
        for token in interpol_var=1 beta_fix=1d-4 pressure_fix=.true. ic_refmap_fixed=.true. nstepmax="$n" levelmin=6 levelmax=7 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 cosmo=.true. pic=.true. poisson=.true. hydro=.true. use_mond=.false. sink=.false. rt=.false. cooling=.false. metal=.false. t_star=0. dust_mass_enabled=.false. jeans_ncells=0. use_fftw=.true. abort_on_mg_nonconvergence=.true. slope_type="$slope" "riemann='$solver'";do
            grep -Fxq " $token" "$f"
        done
        realpath "$f"|tee -a paths.txt
    done
done <<'METHODS'
llf llf 1
hllc hllc 1
mc hllc 2
METHODS
sha256sum revision.txt stage.sh policy.txt cases.txt parents.sha256 paths.txt */n*/run/effective.nml > stage.sha256
cat cases.txt
df -h "$base"
sha256sum stage.sha256
