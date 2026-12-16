#!/bin/bash
#SBATCH --job-name=rar-wave-fine-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_fine_stage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_fine_stage_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_fine_stage.sbatch")
built=$base/builds/paired_fft128_1760865
ref=$base/runs/paired_fft128_1760865_9af5bb17
small=/gpfs/kjhan/RAR_QUMOND/runs/paired_stream_pair_1760792_7c7c4124
prior=$base/analysis/paired_stream_growth_1761747
(cd "$built"
 grep -Fxq FFT128_BUILD_AND_IC_READY COMPLETE
 echo '2af69eb746b76c99addbd3815868900ecd4a25a4736421a890d7ec273a543680  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256 parents.sha256 fields.sha256
 grep -Fxq 8e0319abfdea32c20414e68d004b35db7141b0ae solver.txt
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
(cd "$ref"
 echo 'e0bc6d6770c0b34d7526467c63ae909a11a0ed19f573cd164f80c43fe50ba5f6  stage.sha256' |sha256sum --status -c
 echo 'c3548fd442a90c3cfca9b6bc9ebee28b940b8bb23355877e1325daa8f7c49b50  newtonian/artifacts.sha256'|sha256sum --status -c
 echo '0eb3e53210b948ef62e0619e14309ed4761f7919ddbcac96f2f861ead1f6ca75  qumond/artifacts.sha256'|sha256sum --status -c
 sha256sum --status -c stage.sha256 parents.sha256 {qumond,newtonian}/{artifacts,raw,inputs}.sha256)
(cd "$prior"
 echo 'f272e9f410af093758f2f1e3776df7eeb4380a9083b6b9b951bdf209b55853a3  artifacts.sha256'|sha256sum --status -c
 sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
(cd "$small"
 echo 'e5d26131bd9990b0f199c6a50b001362e514b299934f82a891337c0376e08bdc  stage.sha256'|sha256sum --status -c
 sha256sum --status -c stage.sha256 parents.sha256 mc/{newtonian,qumond}/n68/{artifacts,raw,inputs}.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
out=$base/runs/paired_stream_fine_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" stage.sbatch
echo "$rev" > revision.txt
echo "$built" > build.txt
cat > launch.txt <<EOF
Short gas test at z=49 on the 128/256 fixed hierarchy. One CPU rank on Grammar.
Matched 25 comoving Mpc/h periodic cube, 14146 signed modes, initial cutoff 15.
Omega_b=Omega_m=0.0493017. GRAFIC deltab, velbx, velby, velbz, central quarter refined.
2326528 leaves, 1920000 grid capacity, no particles. dt 0.02, no subcycling.
Adiabatic 18-variable Euler gas, gamma 5/3, HLLC, monotonized central slopes (type 2), pressure fix off.
No cooling, UV, stars, feedback, sinks, metals, dust, RT, Jeans floor or external field.
One FFT preconditioned composite solve per Newtonian call and two for QUMOND. True residual 1e-9.
Separate two-step preflight for each gas before releasing the matched 68-step gas histories.
noutput=1 aout=1.1 (z=-0.09091, unreachable), tout=1e100, foutput=fbackup=1000000000.
No reachable dumps or backups, projected total 0 bytes. A hypothetical dump is of order 1.6 GiB.
Reserve 8 GiB for diagnostics and copies. Free bytes $free. Do not request manual output.
Transfer conserved variables. No internal energy replacement. Reuse isolated solver from build 1760865. Each task requests 16 GiB and 1 CPU with two hours of wall time.
Compare the change in D from LLF to HLLC MC on both meshes and from N=64 to N=128 for each method. Restrict to 32 cubed and normalize all changes by the norm of D for LLF at N=128 in each band. Use 0 to 7, 7 to 15, 7 to 10 and 10 to 15 with each left edge excluded. Report the difference of the two changes. No convergence or gravity discrimination follows from only two methods and resolutions.
EOF
for branch in newtonian qumond;do
    echo "mc $branch hllc 2" >> cases.txt
    for n in 2 68;do
        key=mc/$branch/n$n
        mkdir -p "$key/run"
        for l in 7 8;do ln -s "$built/7/ic$l" "$key/ic$l";done
        f=$key/run/effective.nml
        src=$ref/$branch/run/effective.nml
        sed -e "s/^ nstepmax=68$/ nstepmax=$n/" -e 's/^ slope_type=9$/ slope_type=2/' -e "s/^ riemann='llf'$/ riemann='hllc'/" "$src" > "$f"
        sed -e "s/^ nstepmax=$n$/ nstepmax=68/" -e 's/^ slope_type=2$/ slope_type=9/' -e "s/^ riemann='hllc'$/ riemann='llf'/" "$f" | cmp - "$src"
        sed -e 's|\.\./ic7|../ic8|' -e 's|\.\./ic6|../ic7|' -e 's/levelmin=6/levelmin=7/' -e 's/levelmax=7/levelmax=8/' -e 's/ngridtot=240000/ngridtot=1920000/' -e 's/=7\*/=8*/' "$small/$f" |cmp - "$f"
        mond=.false.
        if [[ $branch == qumond ]];then mond=.true.;fi
        for token in "nstepmax=$n" "use_mond=$mond" cosmo=.true. hydro=.true. pic=.false. poisson=.true. levelmin=7 levelmax=8 ic_refmap_fixed=.true. noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 use_fftw=.true. cooling=.false. metal=.false. sink=.false. rt=.false. t_star=0. eps_star=0. jeans_ncells=0. dust_mass_enabled=.false. pressure_fix=.false. "slope_type=2" "riemann='hllc'" abort_on_mg_nonconvergence=.true.;do
            grep -Fxq " $token" "$f"
        done
        if grep -Eq '^[ ]*(interpol_var|beta_fix)[ ]*=' "$f";then exit 1;fi
        realpath -e "$f" >> launch.txt
    done
done
sha256sum "$built"/{inputs.sha256,source/bin/ramses_final3d} "$ref"/{stage.sha256,{newtonian,qumond}/artifacts.sha256} "$small"/{stage.sha256,mc/{newtonian,qumond}/n68/artifacts.sha256} "$prior/artifacts.sha256" > parents.sha256
sha256sum stage.sbatch *.txt parents.sha256 */*/n*/run/effective.nml > stage.sha256
sha256sum --status -c stage.sha256 parents.sha256
cat launch.txt
sha256sum stage.sha256
echo STREAM_FINE_READY > COMPLETE
