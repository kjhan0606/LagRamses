#!/bin/bash
# Stage a short G451 restart comparison only. Neither arm writes a snapshot.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
prior=$base/runs/g451_extend_q_1804769
stock=$base/builds/peak_morton_1793072
objects=$base/builds/peak_morton_1793431
trial=$base/builds/g451_balance_build_1892149
rev=${1:?source revision}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_balance_stage.sh)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
grep -Fxq 'G451_EXTENDED_VERIFIED q' "$prior/COMPLETE"
grep -Fxq 00003 "$prior/output_00003/COMPLETE"
grep -Fxq 'WIDE_BUILD_VERIFIED' "$stock/COMPLETE"
grep -Fxq 'WIDE_BUILD_VERIFIED' "$objects/COMPLETE"
grep -Fxq 'G451_BALANCE_BUILD_VERIFIED' "$trial/COMPLETE"
grep -Fxq 057190887c8c7136747de8c7921b309fee187268 "$stock/revision.txt"
grep -Fxq 3cfd1e72e0a5907ffe0b6806a4246bc701f9009c "$objects/revision.txt"
grep -Fxq a50652ca74e990b5fe492dd1b127c9ea5fd7e4f6 "$trial/revision.txt"
cmp "$prior/zoom_hydro_runtime.sh" <(show provenance/tools/zoom_hydro_runtime.sh)
cmp "$trial/pristine/qumond_composite_runtime.f90" <(show patch/lagRamses/qumond_composite_runtime.f90)
cmp "$trial/pristine/restore_hdf5.f90" <(show patch/lagRamses/restore_hdf5.f90)
cmp "$trial/g451_balance_sources.py" <(show provenance/tools/g451_balance_sources.py)
cmp "$prior/ramses_final3d" "$stock/source/bin/ramses_final3d"
cmp <(grep -v '^GITHASH=' "$stock/build_options.txt") <(grep -v '^GITHASH=' "$objects/build_options.txt")
for opt in RAR_POPIII=1 RAR_POPIII_Q_MPI=1 MORTON128=1 NVAR=19 PHASE0_STELLAR_ENRICHMENT=1 \
           HDF5=1 USE_FFTW=1 SNRT=0 USE_CUDA=0 QUMOND_CHEB8=1; do
    grep -Fxq "$opt" "$objects/build_options.txt"
done
for donor in "$stock" "$objects"; do
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' \
        "$donor/source/patch/lagRamses/amr_step.jaehyun.f90"
done
for marker in RAR_G451_TRIAL_V1 RAR_G451_SPATIAL_V1; do
    grep -aFq "$marker" "$trial/ramses_final3d"
done
grep -aFq 'RAR_QUMOND_REGRID_GAS_HISTORY_V1' "$trial/ramses_final3d"
for mode in 0 1; do
    grep -Fq 'PASS fixed-epoch QUMOND interface regression' "$trial/epoch$mode.log"
done
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 4294967296
test "$(stat -c %s "$prior/output_00003/data_00003.h5")" = 10852315008
out=$(mktemp -d "$base/runs/g451_balance_XXXXXXXX")
echo "$out"
cd "$out"
show provenance/tools/g451_balance_stage.sh >stage.sh
echo "$rev" >revision.txt
show provenance/tools/g451_balance.sbatch >job.sbatch
show provenance/tools/g451_balance.py >g451_balance.py
show provenance/tools/zoom_resume.py >zoom_resume.py
# Require the trial's own restore marker while keeping the clock and inventory checks.
grep -q "HDF5: streaming restore with saved Hilbert ownership" zoom_resume.py
sed 's/HDF5: streaming restore with saved Hilbert ownership/HDF5: trial streaming redistribution/' zoom_resume.py >zoom_balanced.py
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,zoom_hydro_runtime.sh} .
show provenance/results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
cat >donors.sha256 <<EOF
e9a43e9f929825374156f75a435a5a870b18f934f8e197f7ffdeeb136e067433  $prior/artifacts.sha256
7f10f71d06ae1384059b60abf6040cf614aca74aa666f70279e2e33d969ee795  $prior/checkpoint.sha256
45dc8c8d14042da0ada1b59df6270fb611272e05e0366c55fda46b45e50c9214  $prior/effective.nml
4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  $prior/ramses_final3d
c17cac5ea29321c51799d132f23348ae055f09437dea171d479e34670dba9d8d  $stock/artifacts.sha256
0c5d1ab8e5e80699c76b57a70e9d9bcbfe38c0d02aaf6088c64f70ed2960acb8  $objects/artifacts.sha256
74549ba3ea4729fd15b4c6ec5860d70391df74118303dc594ebc90ce0180024f  $trial/artifacts.sha256
bacfeeadfffe8f34078a04764c8be58fd37826a55971ab0bb4e3a2c710a70a23  $trial/ramses_final3d
EOF
sha256sum --strict --status -c donors.sha256
{
    echo "Short paired QUMOND evolution test from G451 step 480 through update 483."
    echo "Common input $prior/output_00003/data_00003.h5 (10852315008 bytes, linked)."
    echo "16 ranks, 20 GiB per CPU. Both use remapped guesses. Only rank boundaries differ."
    echo "Both runs use a dummy aout=1.1 and tout=1e100. No requested redshifts."
    echo "Expected new snapshots 0. Expected backups 0. New dump bytes 0."
    echo "4 GiB working allowance for two executables and logs. Free bytes $free."
} >policy.txt
for arm in balanced reference; do
    mkdir -p "$arm/output_00003"
    for key in ic{8..12} ssp; do
        test -d "$prior/$key"
        ln -s "$prior/$key" "$arm/$key"
    done
    for key in COMPLETE data_00003.h5 info_00003.txt; do
        ln -s "$prior/output_00003/$key" "$arm/output_00003/$key"
    done
    src=$trial
    cp "$src/ramses_final3d" "$arm/"
    cmp "$arm/ramses_final3d" "$src/ramses_final3d"
    # All physical and refinement settings are pinned by the original namelist hash.
    sed 's/^ nrestart=2$/ nrestart=3/;s/^ nstepmax=481$/ nstepmax=484/;s/^ foutput=480$/ foutput=1000000000/' \
        "$prior/effective.nml" >"$arm/effective.nml"
    for setting in nrestart=3 nstepmax=484 noutput=1 aout=1.1 tout=1.0d100 \
        foutput=1000000000 fbackup=1000000000 levelmin=8 levelmax=20 \
        nremap=0 nsubcycle=13*1 ngridtot=40000000 nparttot=4194304 \
        omega_m=0.0493017 omega_b=0.0493017 omega_l=0.9506983 mond_type=1 mond_mu_type=1 \
        n_star=1.0 eps_star=0.01 haardt_madau=.true. create_sinks=.true. \
        cosmo=.true. hydro=.true. pic=.true. sink=.true. poisson=.true. use_mond=.true. \
        use_fftw=.true. interpol_type=0 pressure_fix=.false. courant_factor=0.4 \
        cooling=.true. metal=.true. agn=.true. smbh=.true. rt=.false. dust_mass_enabled=.false. \
        rar_birth_level=20 rar_composite_birth=.true. abort_on_mg_nonconvergence=.true.; do
        test "$(grep -Fxc "$setting" <(sed 's/^ *//' "$arm/effective.nml"))" = 1
    done
    {
        echo "$out/$arm/effective.nml"
        grep -E '^ *(nrestart|nstepmax|noutput|aout|tout|foutput|fbackup)=' "$arm/effective.nml"
    } >>policy.txt
done
cmp reference/ramses_final3d balanced/ramses_final3d
cmp reference/effective.nml balanced/effective.nml
sha256sum stage.sh job.sbatch revision.txt donors.sha256 policy.txt *.py zoom_hydro_runtime.sh \
    parent_cells.csv.gz {reference,balanced}/{ramses_final3d,effective.nml} >staged.sha256
cat policy.txt
