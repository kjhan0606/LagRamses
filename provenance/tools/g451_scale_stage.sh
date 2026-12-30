#!/bin/bash
# Stage short, isolated restarts. Both the physical state and the code come from the same parent.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_scale_stage.sh)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case "$model" in
 l) old=8; ranks=32; mem=12288; pack=1896246; id=1804770; ref=1804836; end=576
    digest=9d1f04669139202cd62736accb29b35b30f727acfad066643ce0d1578e396353
    exe=7aadcfd06a9c0c3928763db5bfb29e25ab0ff6dd71f44849476b85be247e2104
    deck=4f63737643ab78694f5d515850209e763a141b2d62218db90b52c986d53640b0
    specific=(use_mond=.false. nremap=10 rar_adaptive_birth=.true. aexp_step_limit=0.0009
              omega_m=0.3149999976158142 omega_b=0.04930169880390167 m_refine=100*8.0d0
              nparttot=256000000 ngridmax=0 npartmax=0 match_aout=.true.) ;;
 q) old=16; ranks=64; mem=8192; pack=1895711; id=1804769; ref=1804835; end=484
    digest=624560be32a991d64e10c4cd603d7a58e6acec856576a5005954847a36f61aaf
    exe=4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9
    deck=45dc8c8d14042da0ada1b59df6270fb611272e05e0366c55fda46b45e50c9214
    specific=(use_mond=.true. nremap=0 rar_composite_birth=.true. nparttot=4194304
              omega_m=0.0493017 omega_b=0.0493017 m_refine=32768.,4096.,512.,64.,9*8.
              mond_type=1 mond_mu_type=1) ;;
 *) exit 2 ;;
esac
case "$model:${3:-$ranks}" in
 l:32|q:64) ;;
 l:128) ranks=128; mem=4096; pack=1896533
        digest=d3437764de4a9ca34b2a4217c7808a585eb32b267e5afc78ffe486d08bb86209 ;;
 q:128) ranks=128; mem=6144; pack=1896534
        digest=48389eb736bb761c5aed0e01fb45f75a4ca4cf43296ecb6f09c05b829f79b561 ;;
 *) exit 2 ;;
esac
prior=$base/runs/g451_extend_${model}_$id
later=$base/runs/g451_step621_${model}_$ref
copy=$base/analysis/g451_repack_$pack
grep -Fxq "G451_REPACK_VERIFIED_${model}_$ranks" "$copy/COMPLETE"
grep -Fxq "G451_EXTENDED_VERIFIED $model" "$prior/COMPLETE"
test "$copy/original" -ef "$prior/output_00003"
test ! -e "$prior/output_00003/POISSON_PHI_VALID"
test ! -e "$copy/output_00003/POISSON_PHI_VALID"
test "$later/output_00003/data_00003.h5" -ef "$prior/output_00003/data_00003.h5"
test ! -e "$copy/FAILED"
cmp "$prior/ramses_final3d" "$later/ramses_final3d"
cmp "$prior/zoom_hydro_runtime.sh" <(show zoom_hydro_runtime.sh)
cmp "$later/zoom_hydro_runtime.sh" "$prior/zoom_hydro_runtime.sh"
out=$(mktemp -d "$base/runs/g451_scale_${model}_XXXXXXXX")
cd "$out"
echo "$rev" >revision.txt
printf '%s %s %s %s %s %s\n' "$model" "$ranks" "$mem" "$pack" "$id" "$ref" >run.txt
printf '%s  %s\n' "$digest" "$copy/artifacts.sha256" "$deck" "$prior/effective.nml" "$exe" "$prior/ramses_final3d" >parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$copy"; sha256sum --strict --status -c artifacts.sha256 parents.sha256)
cp "$prior/ramses_final3d" .
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
for file in g451_scale.py zoom_hydro_runtime.sh zoom_resume.py; do
    show "$file" >"$file"
done
cp "$copy/layout.json" .
cp "$0" stage.sh
show g451_scale.sbatch >job.sbatch
# The original LCDM continuation is still running. Freeze only its first four complete updates.
awk '{print} /Total running time:/{if (++n==4) exit} END {if(n!=4)exit 1}' "$later/rank_0.log" >reference.txt
mkdir output_00003
for key in ic{8..12} ssp; do
    test -d "$prior/$key"; ln -s "$prior/$key" .
done
for key in COMPLETE data_00003.h5 info_00003.txt; do
    ln -s "$copy/output_00003/$key" "output_00003/$key"
done
sed -e 's/nrestart=2$/nrestart=3/' -e "s/nstepmax=[0-9]*$/nstepmax=$end/" \
    -e 's/foutput=480$/foutput=1000000000/' -e 's/aout=0.016713407728917315$/aout=1.1/' \
    -e 's/ngridmax=5000000$/ngridmax=0/' -e 's/npartmax=32000000$/npartmax=0/' \
    "$prior/effective.nml" >effective.nml
for setting in "${specific[@]}" nrestart=3 "nstepmax=$end" noutput=1 aout=1.1 tout=1.0d100 \
    foutput=1000000000 fbackup=1000000000 levelmin=8 levelmax=20 "informat=\"hdf5\"" \
    nsubcycle=13*1 ngridtot=40000000 ngridmax_auto=.false. npartmax_auto=.false. \
    n_star=1.0 eps_star=0.01 haardt_madau=.true. create_sinks=.true. \
    cosmo=.true. hydro=.true. pic=.true. sink=.true. poisson=.true. \
    use_fftw=.true. interpol_type=0 pressure_fix=.false. courant_factor=0.4 slope_type=1 \
    cooling=.true. metal=.true. agn=.true. smbh=.true. rt=.false. dust_mass_enabled=.false. \
    rar_birth_level=20 rar_early_gas_refine=.true. abort_on_mg_nonconvergence=.true. maxiter_fine=100 \
    "riemann='hllc'" "radiation_transport='none'" jeans_ncells=0. neq_chem=.false. sink_AGN=.true.; do
    test "$(grep -Fxc "$setting" <(sed 's/^ *//' effective.nml))" = 1 || { echo "Missing $setting"; exit 2; }
done
grep -Fq "feedback_mode='channel_resolved'" effective.nml
grep -Fq 'use_snii=.true.' effective.nml
if [[ $ranks == 128 ]]; then
    # Freeze the physical comparison to exactly the same input and four
    # reference updates used by the two smaller scaling runs.
    if [[ $model == l ]]; then
        expected=3144d98216033545b2a63cd2f5c1acece216ecb10138bb671d7f408fa3c3aac9
        refsum=ee222ff7d3c9cc87170284a01d0cd265dc9b1416823da4b090a3d0a591faf462
    else
        expected=d59373bc433140da23fd767fa36076ed1921164f73266dc77324cff241d535b4
        refsum=4f4bc329a01d4b424f4d69f6938b7ba6c22ccf03ae679b0905f40eaa64e0de50
    fi
    printf '%s  effective.nml\n%s  reference.txt\n' "$expected" "$refsum" |sha256sum --strict --status -c -
fi
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
cat >policy.txt <<EOF
G451 $model short hydrodynamic evolution from z=58.832. First four updates ending before step $end.
Effective namelist $out/effective.nml
$old to $ranks MPI ranks at $mem MiB per CPU. One thread each. Shared nodes.
Read existing $copy/output_00003 via links ($(stat -Lc %s output_00003/data_00003.h5) bytes).
noutput=1, dummy aout=1.1 and tout=1e100. No scheduled epoch. foutput=fbackup=1000000000.
Zero new dumps or backups, 0 bytes. Allow 4 GiB for executable, scripts and logs. Free bytes $free.
Same physics and executable as $prior and $later. Only rank layout, allocation limits and stop/output controls change.
EOF
sha256sum stage.sh revision.txt job.sbatch run.txt policy.txt effective.nml layout.json reference.txt \
    *.py ramses_final3d zoom_hydro_runtime.sh ssp/* >inputs.sha256
cat policy.txt
echo "$out"
